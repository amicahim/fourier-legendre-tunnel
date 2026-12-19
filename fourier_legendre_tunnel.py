"""Fourier-Legendre model for staged tunnel-support interaction.

Accompanying code for:
    Semi-Analytical Fourier-Legendre Model for Elastoplastic Tunnel-Support
    Interaction Under Biaxial Loading.

Public interface
----------------
solve_tunnel(...) accepts 11 physical inputs. Stresses and elastic
moduli are in MPa; lengths are in m; friction angle is in degrees.
The initial axial stress is fixed to sigma_z = sigma_h = K*sigma_v.
The replacement core has E_core = alpha*E and nu_core = nu.

Outputs include final supported wall/roof radial displacements, the largest
recorded absolute wall/roof movements over accepted construction increments,
and final full-circumference liner axial-force and bending-moment profiles
with their maximum absolute values. Negative radial displacement is inward;
liner axial force is compression-positive. Units are mm, kN/m, and kN.m/m.

"""

from functools import lru_cache
from itertools import combinations
from pathlib import Path
from types import MappingProxyType
import csv
import json

import numpy as np
from numpy.polynomial.legendre import leggauss, legval, legder
from scipy.linalg import cho_factor, cho_solve, solve
from threadpoolctl import threadpool_limits

__all__ = [
    "solve_tunnel", "print_summary", "plot_liner_profiles", "export_results",
    "example", "EXAMPLE_INPUTS", "NUMERICAL_SETTINGS",
]
__version__ = "1.0.0"

PHYSICAL_INPUT_NAMES = (
    "c_MPa", "phi_deg", "E_MPa", "nu", "sigma_v_MPa", "K", "radius_m",
    "alpha", "liner_E_MPa", "liner_nu", "liner_thickness_m",
)

# These are numerical controls, not fitted response coefficients.
NUMERICAL_SETTINGS = MappingProxyType(dict(
    radial_terms=18, angular_modes=8, radial_points=72, angular_points=64,
    beam_segments=96, release_step=0.025, tolerance=1e-7, max_iterations=40,
))

CORE_MECHANICS_SHA256 = '15c03f734e0fdb40af1fcca624a426920ff258a6c028202f580807806fa68580'


class _MohrCoulomb:
    """Compression-positive stresses; E=1 internally.

    Voigt order: rr, theta-theta, zz, r-theta.
    Strains use engineering shear. Shear dilation and tensile strength are zero.
    """

    def __init__(self, nu, phi_rad, q_normalized):
        self.N = (1 + np.sin(phi_rad)) / (1 - np.sin(phi_rad))
        self.q = q_normalized
        self.G = 1 / (2 * (1 + nu))
        lame = nu / ((1 + nu) * (1 - 2 * nu))
        self.C = np.zeros((4, 4))
        self.C[:3, :3] = lame
        self.C[np.arange(3), np.arange(3)] += 2 * self.G
        self.C[3, 3] = self.G
        self.S = np.linalg.inv(self.C)

        faces, flows, intercepts = [], [], []
        for i in range(3):
            for j in range(3):
                if i == j:
                    continue
                f, g = np.zeros(3), np.zeros(3)
                f[i], f[j] = 1, -self.N
                g[i], g[j] = 1, -1       # Zero-dilation shear flow.
                faces.append(f)
                flows.append(g)
                intercepts.append(self.q)
        for i in range(3):
            f = np.zeros(3)
            f[i] = -1                  # Associated zero-tension cutoff.
            faces.append(f)
            flows.append(f.copy())
            intercepts.append(0.0)
        self.faces = np.array(faces)
        self.flows = np.array(flows)
        self.intercepts = np.array(intercepts)

        # Precompute independent active sets for edges and tensile returns.
        self.active_sets = []
        Cn = self.C[:3, :3] / (2 * self.G)
        for size in (1, 2, 3):
            for ids in combinations(range(9), size):
                ids = np.array(ids)
                A = self.faces[ids]
                CB = Cn @ self.flows[ids].T
                H = A @ CB
                if np.linalg.cond(H) < 1e10:
                    self.active_sets.append((ids, A, CB, np.linalg.inv(H)))

    def _return_principals(self, trial):
        # Trial principal stresses are sorted from largest to smallest.
        N, q = self.N, self.q
        stress = trial.copy()
        active = np.zeros(len(trial), dtype=bool)
        F = trial[:, 0] - N * trial[:, 2] - q
        yielded = F > 1e-11
        if yielded.any():
            t = trial[yielded]
            r = t.copy()
            delta = F[yielded] / (1 + N)
            r[:, 0] -= delta
            r[:, 2] += delta
            top = r[:, 0] < t[:, 1] - 1e-11
            bottom = r[:, 2] > t[:, 1] + 1e-11
            if top.any():
                z = (t[top].sum(axis=1) - 2 * q) / (2 * N + 1)
                r[top, 2] = z
                r[top, 0] = r[top, 1] = N * z + q
            if bottom.any():
                z = (t[bottom].sum(axis=1) - q) / (N + 2)
                r[bottom, 0] = N * z + q
                r[bottom, 1] = r[bottom, 2] = z
            stress[yielded] = r
            active[yielded] = True

        bad = (
            (stress[:, 2] < -1e-10)
            | (stress @ self.faces.T - self.intercepts > 1e-8).any(axis=1)
            | (np.diff(stress, axis=1) > 1e-8).any(axis=1)
        )
        if bad.any():
            indices = np.flatnonzero(bad)
            t = trial[indices]
            pending = np.ones(len(indices), dtype=bool)
            for ids, A, CB, Hinv in self.active_sets:
                j = np.flatnonzero(pending)
                if not len(j):
                    break
                multipliers = (t[j] @ A.T - self.intercepts[ids]) @ Hinv.T
                r = t[j] - multipliers @ CB.T
                ok = (
                    (multipliers >= -1e-9).all(axis=1)
                    & (r @ self.faces.T - self.intercepts <= 2e-8).all(axis=1)
                    & (np.diff(r, axis=1) <= 1e-8).all(axis=1)
                )
                good = j[ok]
                stress[indices[good]] = r[ok]
                active[indices[good]] = True
                pending[good] = False
            if pending.any():
                raise RuntimeError("The local Mohr-Coulomb return did not converge.")
        return stress, active

    def stress_return(self, trial):
        mean = (trial[:, 0] + trial[:, 1]) / 2
        dev = (trial[:, 0] - trial[:, 1]) / 2
        radius = np.hypot(dev, trial[:, 3])
        principals = np.column_stack(
            (mean + radius, mean - radius, trial[:, 2])
        )
        order = np.argsort(-principals, axis=1)
        sorted_trial = np.take_along_axis(principals, order, axis=1)
        returned, active = self._return_principals(sorted_trial)
        restored = np.empty_like(returned)
        np.put_along_axis(restored, order, returned, axis=1)
        c = np.divide(dev, radius, out=np.ones_like(radius), where=radius > 1e-14)
        s = np.divide(trial[:, 3], radius, out=np.zeros_like(radius),
                      where=radius > 1e-14)
        mean = (restored[:, 0] + restored[:, 1]) / 2
        delta = (restored[:, 0] - restored[:, 1]) / 2
        return np.column_stack(
            (mean + delta * c, mean - delta * c, restored[:, 2], delta * s)
        ), active


@lru_cache(maxsize=2)
def _spectral_basis(J, M, nr, nt):
    """Global Fourier-Legendre displacement basis, using y=R/r."""
    nodes, weights = leggauss(nr)
    y, wy = (nodes + 1) / 2, weights / 2
    nodes, weights = leggauss(nt)
    theta, wt = (nodes + 1) * np.pi / 4, weights * np.pi / 4
    Y, T = np.meshgrid(y, theta, indexing="ij")
    W = (4 * wy[:, None] * wt[None, :] / Y**3).ravel()
    Y, T = Y.ravel(), T.ravel()
    spec = []
    for m in range(M + 1):
        spec.extend((0, 2 * m, j) for j in range(J))
        if m:
            spec.extend((1, 2 * m, j) for j in range(J))
    B = np.zeros((len(Y), 3, len(spec)))
    for k, (component, n, j) in enumerate(spec):
        coefficients = np.zeros(j + 1)
        coefficients[j] = 1
        P = legval(2 * Y - 1, coefficients)
        dP = (2 * legval(2 * Y - 1, legder(coefficients))
              if j else np.zeros_like(Y))
        f, df = Y * P, P + Y * dP
        if component == 0:
            B[:, 0, k] = -Y**2 * df * np.cos(n * T)
            B[:, 1, k] = Y * f * np.cos(n * T)
            B[:, 2, k] = -n * Y * f * np.sin(n * T)
        else:
            B[:, 1, k] = n * Y * f * np.cos(n * T)
            B[:, 2, k] = -(Y**2 * df + Y * f) * np.sin(n * T)
    return Y, T, W, B, tuple(spec)


def _wall_field(theta, spec, nu, chi):
    """Normalized wall displacement: U = release * UK + H @ amplitudes."""
    G = 1 / (2 * (1 + nu))
    UK = np.column_stack((
        -1 + (3 - 4 * nu) * chi * np.cos(2 * theta),
        -(3 - 4 * nu) * chi * np.sin(2 * theta)
    )) / (2 * G)
    H = np.zeros((len(theta), 2, len(spec)))
    for k, (component, n, _) in enumerate(spec):
        H[:, component, k] = (np.cos(n * theta) if component == 0
                              else np.sin(n * theta))
    return UK, H


class _BeamLiner:
    """2D Euler-Bernoulli frame segments along a quarter circular ring.

    Translations are bonded to the spectral ground at the beam nodes.
    End rotations are zero; interior rotations are statically condensed.
    Coordinates are divided by R; E_ground=1; unit tunnel length is used.
    The ring centreline is idealized at the excavation radius R.

    """

    def __init__(self, spec, nu, chi, modulus_ratio, thickness_ratio, segments):
        self.theta = np.linspace(0, np.pi / 2, segments + 1)
        nn = segments + 1
        xy = np.column_stack((np.cos(self.theta), np.sin(self.theta)))
        self.UK_polar, Hpolar = _wall_field(self.theta, spec, nu, chi)
        cs, sn = np.cos(self.theta), np.sin(self.theta)
        self.UK = np.column_stack((
            cs * self.UK_polar[:, 0] - sn * self.UK_polar[:, 1],
            sn * self.UK_polar[:, 0] + cs * self.UK_polar[:, 1]
        )).ravel()
        self.H = np.stack((
            cs[:, None] * Hpolar[:, 0] - sn[:, None] * Hpolar[:, 1],
            sn[:, None] * Hpolar[:, 0] + cs[:, None] * Hpolar[:, 1]
        ), axis=1).reshape(2 * nn, len(spec))
        # Exact symmetry translations: uy=0 at wall, ux=0 at roof.
        self.H[[1, 2 * (nn - 1)]] = 0
        self.UK[[1, 2 * (nn - 1)]] = 0
        EA = modulus_ratio * thickness_ratio
        EI = modulus_ratio * thickness_ratio**3 / 12
        K = np.zeros((3 * nn, 3 * nn))
        self.elements = []
        for e in range(segments):
            dx, dy = xy[e + 1] - xy[e]
            L = np.hypot(dx, dy)
            c, s = dx / L, dy / L
            a, b, d, f, g = EA / L, 12 * EI / L**3, 6 * EI / L**2, 4 * EI / L, 2 * EI / L
            kl = np.array([
                [a, 0, 0, -a, 0, 0],
                [0, b, d, 0, -b, d],
                [0, d, f, 0, -d, g],
                [-a, 0, 0, a, 0, 0],
                [0, -b, -d, 0, b, -d],
                [0, d, g, 0, -d, f]
            ])
            Q = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
            T = np.zeros((6, 6))
            T[:3, :3] = T[3:, 3:] = Q
            ids = np.arange(3 * e, 3 * e + 6)
            K[np.ix_(ids, ids)] += T.T @ kl @ T
            self.elements.append((ids, T, kl))
        self.trans = np.column_stack((3 * np.arange(nn), 3 * np.arange(nn) + 1)).ravel()
        # End rotational DOFs are omitted, so both remain exactly zero.
        self.rot = 3 * np.arange(1, nn - 1) + 2
        Ktt = K[np.ix_(self.trans, self.trans)]
        if EA > 0 and EI > 0:
            Krt = K[np.ix_(self.rot, self.trans)]
            self.rotation_map = -cho_solve(cho_factor(K[np.ix_(self.rot, self.rot)]), Krt)
            self.K = Ktt + Krt.T @ self.rotation_map
        else:
            self.rotation_map = np.zeros((len(self.rot), 2 * nn))
            self.K = np.zeros_like(Ktt)
        self.K = (self.K + self.K.T) / 2
        # Ground integrals cover four reflected quarters; so must liner work.
        self.Kreduced = 4 * self.H.T @ self.K @ self.H
        self.Kreduced = (self.Kreduced + self.Kreduced.T) / 2
        self.drive = 4 * self.H.T @ self.K @ self.UK

    def response(self, delta, p, R, E):
        nn = len(self.theta)
        d = np.zeros(3 * nn)
        d[self.trans] = delta
        d[self.rot] = self.rotation_map @ delta
        forces = np.array([kl @ (T @ d[ids]) for ids, T, kl in self.elements])
        # Force and moment scales for a one-metre length along the tunnel.
        fs, ms = 1000 * p * R, 1000 * p * R**2
        return {
            "liner_node_theta_deg": np.rad2deg(self.theta),
            "liner_element_theta_deg": np.rad2deg((self.theta[1:] + self.theta[:-1]) / 2),
            "liner_rotation_rad": d[2::3] * p / E,
            "liner_N_compression_kN_per_m": -forces[:, 3] * fs,
            "liner_M_start_kNm_per_m": -forces[:, 2] * ms,
            "liner_M_end_kNm_per_m": forces[:, 5] * ms,
            "liner_V_kN_per_m": forces[:, 1] * fs,
        }


class _ElasticCore:
    """Exact elastic-disk boundary stiffness for the retained Fourier modes.

    Same Poisson ratio as the ground, E_core/E_ground=alpha, plane strain.
    """

    def __init__(self, spec, nu, chi, alpha):
        self.K = np.zeros((len(spec), len(spec)))
        self.drive = np.zeros(len(spec))
        Gc = alpha / (2 * (1 + nu))
        kappa = 3 - 4 * nu
        Gg = 1 / (2 * (1 + nu))
        self.modes = []
        for n in sorted({s[1] for s in spec}):
            components = (0,) if n == 0 else (0, 1)
            L = np.array([
                [float(comp == component and frequency == n)
                 for comp, frequency, _ in spec]
                for component in components
            ])
            if n == 0:
                D = np.array([[alpha / ((1 + nu) * (1 - 2 * nu))]])
                S = 2 * np.pi * D
                uk = np.array([-1 / (2 * Gg)])
            else:
                d = n - 1 + (n + 1) / kappa
                o = -(n - 1) + (n + 1) / kappa
                D = Gc * np.array([[d, o], [o, d]])
                S = np.pi * D
                uk = (kappa * chi / (2 * Gg) * np.array([1., -1.])
                      if n == 2 else np.zeros(2))
            self.K += L.T @ S @ L
            self.drive += L.T @ S @ uk
            self.modes.append((n, L, D, uk))
        self.K = (self.K + self.K.T) / 2


def _solve_core_replacement(c, phi, E, nu, sv, sh, sz, R, alpha,
                            liner_E, liner_nu, thickness, plane_strain_liner,
                            J, M, nr, nt, segments, release_step,
                            tolerance, max_iterations):
    p = (sv + sh) / 2
    chi = (sv - sh) / (sv + sh)
    q = 2 * c * np.sqrt((1 + np.sin(phi)) / (1 - np.sin(phi))) / p
    material = _MohrCoulomb(nu, phi, q)
    Y, T, W, B, spec = _spectral_basis(J, M, nr, nt)
    plane = np.array([0, 1, 3])
    Ce = material.C[np.ix_(plane, plane)]
    C43 = material.C[:, plane]
    initial = np.column_stack((
        1 - chi * np.cos(2 * T), 1 + chi * np.cos(2 * T),
        np.full(len(Y), sz / p), chi * np.sin(2 * T)
    ))
    G = material.G
    kirsch_strain = np.column_stack((
        Y**2 * (1 - chi * (4 * (1 - nu) - 3 * Y**2) * np.cos(2 * T)),
        -Y**2 + chi * (4 * nu * Y**2 - 3 * Y**4) * np.cos(2 * T),
        chi * (-4 * Y**2 + 6 * Y**4) * np.sin(2 * T)
    )) / (2 * G)
    Ke = np.einsum("pik,ij,pjl,p->kl", B, Ce, B, W, optimize=True)
    effective_liner_E = liner_E / (1 - liner_nu**2) if plane_strain_liner else liner_E
    liner = _BeamLiner(spec, nu, chi, effective_liner_E / E, thickness / R, segments)
    core = _ElasticCore(spec, nu, chi, alpha)
    a = np.zeros(len(spec))
    a_install = a.copy()
    core_reaction = a.copy()
    plastic_strain = np.zeros((len(Y), 4))
    scale_mm = 1000 * p * R / E
    axes_UK, axes_H = _wall_field(np.array([0., np.pi / 2]), spec, nu, chi)
    history = [dict(stage=1, stage_progress=1., wall_mm=0., roof_mm=0.,
                    iterations=0, relative_residual=0.)]
    reduced_steps = 0
    stage_residuals = {}
    plastic_count_install = 0

    def evaluate(coefficients, target, committed, stage, tangent=False):
        # Stage 2: release original core prestress with replacement K retained.
        # Stage 3: K_core is absent; release its SAVED reactions with liner active.
        lifting = target if stage == 2 else 1.0
        strain = lifting * kirsch_strain + np.einsum("pik,k->pi", B, coefficients)
        strain4 = np.zeros_like(committed)
        strain4[:, plane] = strain
        trial = initial - (strain4 - committed) @ material.C.T
        stress, active = material.stress_return(trial)
        elastic = initial - lifting * kirsch_strain @ C43.T
        residual = np.einsum("pik,pi,p->k", B, (elastic - stress)[:, plane],
                             W, optimize=True)
        if stage == 2:
            extra = core.K @ coefficients + target * core.drive
            Kextra = core.K
        else:
            extra = (liner.Kreduced @ (coefficients - a_install)
                     + (1 - target) * core_reaction)
            Kextra = liner.Kreduced
        residual += extra
        scale = max(1., np.linalg.norm(Ke @ coefficients),
                    np.linalg.norm(extra),
                    np.linalg.norm(core_reaction) if stage == 3 else 0.)
        jacobian = None
        if tangent:
            jacobian = Ke + Kextra
            if active.any():
                tr = trial[active]
                Cep = np.empty((len(tr), 3, 3))
                dh = 2e-7
                for j in range(3):
                    plus, _ = material.stress_return(tr - dh * C43[:, j])
                    minus, _ = material.stress_return(tr + dh * C43[:, j])
                    Cep[:, :, j] = -(plus[:, plane] - minus[:, plane]) / (2 * dh)
                jacobian -= np.einsum(
                    "pik,pij,pjl,p->kl", B[active], Ce[None, :, :] - Cep,
                    B[active], W[active], optimize=True
                )
        updated = committed + (stress - trial) @ material.S.T
        return residual, jacobian, updated, scale, stress

    for stage in (2, 3):
        factor = cho_factor(Ke + (core.K if stage == 2 else liner.Kreduced))
        progress, step = 0., release_step
        while progress < 1 - 1e-12:
            target = min(1., progress + step)
            guess, success = a.copy(), False
            for iteration in range(max_iterations):
                try:
                    residual, jacobian, updated, scale, stress = evaluate(
                        guess, target, plastic_strain, stage, True)
                except RuntimeError:
                    break
                norm = np.linalg.norm(residual)
                if norm <= tolerance * scale:
                    success = True
                    break
                try:
                    direction = solve(jacobian, -residual, assume_a="gen")
                except np.linalg.LinAlgError:
                    direction = np.linalg.lstsq(jacobian, -residual, rcond=1e-11)[0]
                accepted = None
                for direction_trial in (direction, -cho_solve(factor, residual)):
                    line_factor = 1.
                    for _ in range(14):
                        candidate = guess + line_factor * direction_trial
                        try:
                            r, _, _, _, _ = evaluate(candidate, target, plastic_strain, stage)
                            candidate_norm = np.linalg.norm(r)
                        except RuntimeError:
                            candidate_norm = np.inf
                        if candidate_norm < norm * (1 - 1e-4 * line_factor):
                            accepted = candidate
                            break
                        line_factor *= .5
                    if accepted is not None:
                        break
                if accepted is None:
                    break
                guess = accepted
            if success:
                a, plastic_strain, progress = guess, updated, target
                lifting = progress if stage == 2 else 1.
                axes = lifting * axes_UK + np.einsum("pik,k->pi", axes_H, a)
                history.append(dict(
                    stage=stage, stage_progress=progress,
                    wall_mm=float(axes[0, 0] * scale_mm),
                    roof_mm=float(axes[1, 0] * scale_mm),
                    iterations=iteration + 1, relative_residual=float(norm / scale)))
                if iteration < 7:
                    step = min(release_step, 1.5 * step)
            else:
                step *= .5
                reduced_steps += 1
                if step < 1e-5:
                    raise RuntimeError(
                        f"Equilibrium did not converge in stage {stage}, "
                        f"near stage_progress={progress:.6f}. "
                        "No final prediction was accepted.")
        stage_residuals[stage] = float(norm / scale)
        if stage == 2:
            a_install = a.copy()
            core_reaction = core.K @ a_install + core.drive
            plastic_count_install = int(
                (np.linalg.norm(plastic_strain, axis=1) > 1e-10).sum())
            # Installation is stress-free; keep ALL ground plastic strains.
            history.append(dict(
                stage=3, stage_progress=0.,
                wall_mm=history[-1]["wall_mm"], roof_mm=history[-1]["roof_mm"],
                iterations=0, relative_residual=stage_residuals[2]))

    theta = np.deg2rad(np.arange(0., 360., 4.5))
    UK, H = _wall_field(theta, spec, nu, chi)
    displacement = (UK + np.einsum("pik,k->pi", H, a)) * scale_mm
    at_install = (UK + np.einsum("pik,k->pi", H, a_install)) * scale_mm
    result = dict(
        alpha=alpha, E_core_MPa=alpha * E, core_nu=nu,
        wall_mm=float(displacement[0, 0]), roof_mm=float(displacement[20, 0]),
        installation_wall_mm=float(at_install[0, 0]),
        installation_roof_mm=float(at_install[20, 0]),
        post_install_wall_mm=float(displacement[0, 0] - at_install[0, 0]),
        post_install_roof_mm=float(displacement[20, 0] - at_install[20, 0]),
        theta_deg=np.rad2deg(theta), radial_mm=displacement[:, 0],
        tangential_mm=displacement[:, 1],
        radial_at_installation_mm=at_install[:, 0],
        tangential_at_installation_mm=at_install[:, 1],
        history=history, stage_relative_residuals=stage_residuals,
        equilibrium_residual=stage_residuals[3], step_reductions=reduced_steps,
        plastic_points_at_installation=plastic_count_install,
        plastic_points_final=int((np.linalg.norm(plastic_strain, axis=1) > 1e-10).sum()),
        effective_liner_E_MPa=effective_liner_E,
        ground_r_m=R / Y, ground_theta_deg=np.rad2deg(T),
        ground_stress_MPa=stress * p,
        ground_plastic_strain=plastic_strain * p / E,
        converged=True,
    )
    # Both final and installation fields have the same Kirsch lifting.
    result.update(liner.response(liner.H @ (a - a_install), p, R, E))
    result["max_abs_axial_kN_per_m"] = float(np.max(np.abs(result["liner_N_compression_kN_per_m"])))
    result["max_compression_kN_per_m"] = float(np.max(result["liner_N_compression_kN_per_m"]))
    result["max_abs_moment_kNm_per_m"] = float(max(
        np.max(np.abs(result["liner_M_start_kNm_per_m"])),
        np.max(np.abs(result["liner_M_end_kNm_per_m"]))))
    return result


def _full_liner_profile(result):
    """Reflect quarter-ring section forces; retain both ends without averaging."""
    theta = np.asarray(result["liner_node_theta_deg"], dtype=float)
    axial = np.asarray(result["liner_N_compression_kN_per_m"], dtype=float)
    moment_start = np.asarray(result["liner_M_start_kNm_per_m"], dtype=float)
    moment_end = np.asarray(result["liner_M_end_kNm_per_m"], dtype=float)
    start, end = theta[:-1], theta[1:]
    starts = np.r_[start, 180.0 - end[::-1], 180.0 + start, 360.0 - end[::-1]]
    ends = np.r_[end, 180.0 - start[::-1], 180.0 + end, 360.0 - start[::-1]]
    return {
        "element": np.arange(1, len(starts) + 1),
        "theta_start_deg": starts,
        "theta_end_deg": ends,
        "theta_mid_deg": (starts + ends) / 2,
        "N_compression_kN_per_m": np.r_[axial, axial[::-1], axial, axial[::-1]],
        "M_start_kNm_per_m": np.r_[moment_start, moment_end[::-1],
                                   moment_start, moment_end[::-1]],
        "M_end_kNm_per_m": np.r_[moment_end, moment_start[::-1],
                                 moment_end, moment_start[::-1]],
    }


def solve_tunnel(c_MPa, phi_deg, E_MPa, nu, sigma_v_MPa, K, radius_m,
                 alpha, liner_E_MPa, liner_nu, liner_thickness_m):
    """Solve the three construction stages using exactly 11 physical inputs.

    Parameters
    ----------
    c_MPa : float
        Ground cohesion, MPa; nonnegative.
    phi_deg : float
        Ground friction angle, degrees; 0 <= phi_deg < 90.
    E_MPa : float
        Ground Young's modulus, MPa; positive.
    nu : float
        Ground and core Poisson ratio; -1 < nu < 0.5.
    sigma_v_MPa : float
        Initial vertical compressive stress, MPa; positive.
    K : float
        Horizontal-to-vertical initial stress ratio; positive.
        sigma_h = sigma_z = K*sigma_v_MPa.
    radius_m : float
        Tunnel radius and idealized liner centreline radius, m; positive.
    alpha : float
        Replacement-core modulus ratio E_core/E_ground; 0 <= alpha <= 1.
        This is not a stress-relaxation fraction or distance behind the face.
    liner_E_MPa : float
        Liner Young's modulus, MPa; nonnegative.
    liner_nu : float
        Liner Poisson ratio; -1 < liner_nu < 0.5. The adopted plane-strain
        liner convention uses E_l/(1-nu_l**2) in the beam stiffness.
    liner_thickness_m : float
        Liner thickness, m; nonnegative. A zero thickness or zero liner
        modulus gives the unsupported counterpart under the same stages.

    Returns
    -------
    dict
        Main entries:
        summary : dict
            Explicitly named final and construction-history peak scalar
            results. Liner extrema refer to the final supported stage.
        liner_profile : dict of numpy.ndarray
            384 full-ring beam elements at the published default resolution.
            Angles run counterclockwise from the horizontal, 0 to 360 deg.
            N is constant within each element. M retains both element ends.
        history : list of dict
            Accepted construction increments, their displacements and
            equilibrium diagnostics. Stage progress is local to its stage.
        inputs, derived_inputs, numerical_settings : dict
            Physical inputs, derived quantities, and numerical controls.
        Other entries retain the original solver's quarter-ring forces,
        final ground states, signed displacements, and diagnostics.

    Notes
    -----
    Final wall/roof values are total radial movements relative to Stage 1,
    at theta=0/90 deg. Their absolute magnitudes are separate from peaks
    over construction history, which can precede the final state.
    History peaks are maxima over accepted increments, not analytical
    continuous-time extrema. Liner forces depend on movement after the
    stress-free installation at the end of Stage 2.

    Raises
    ------
    ValueError
        Invalid physical inputs or an inadmissible initial stress state.
    RuntimeError
        Local stress return or global equilibrium fails to converge.
        No final result is returned on failure.
    """
    values = np.asarray([
        c_MPa, phi_deg, E_MPa, nu, sigma_v_MPa, K, radius_m, alpha,
        liner_E_MPa, liner_nu, liner_thickness_m,
    ], dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("All 11 physical inputs must be finite numbers.")
    c, phi, E, nu, sv, K, R, alpha, El, nul, t = map(float, values)
    if c < 0 or E <= 0 or sv <= 0 or K <= 0 or R <= 0 or El < 0 or t < 0:
        raise ValueError(
            "Require c, liner_E and thickness >= 0; E, sigma_v, K and radius > 0.")
    if not (-1 < nu < .5 and -1 < nul < .5 and 0 <= phi < 90 and 0 <= alpha <= 1):
        raise ValueError("Require -1 < Poisson ratios < 0.5, 0 <= phi < 90, 0 <= alpha <= 1.")
    sh = K * sv
    sz = sh
    if not np.isfinite(sh):
        raise ValueError("Derived initial horizontal and axial stresses must be finite.")
    sine = np.sin(np.deg2rad(phi))
    if 1 - sine <= 0:
        raise ValueError("Friction angle is too close to 90 degrees.")
    friction_factor = (1 + sine) / (1 - sine)
    if (min(sv, sh, sz) < -1e-10 or
            max(sv, sh, sz) - friction_factor * min(sv, sh, sz)
            > 2 * c * np.sqrt(friction_factor) + 1e-9):
        raise ValueError("Initial stresses violate Mohr-Coulomb strength or zero tension.")

    settings = dict(NUMERICAL_SETTINGS)
    counts = [settings[k] for k in (
        "radial_terms", "angular_modes", "radial_points", "angular_points",
        "beam_segments", "max_iterations")]
    if any(not np.isfinite(x) or int(x) != x for x in counts):
        raise ValueError("Numerical orders, point counts and iteration limit must be integers.")
    J, M, nr, nt, nb, maxiter = map(int, counts)
    if J < 1 or M < 0 or nr < J + 1 or nt < 2 * M + 1 or nb < max(8, 4 * M) or maxiter < 1:
        raise ValueError("Invalid spectral, quadrature, liner, or iteration resolution.")
    if M == 0 and not np.isclose(K, 1., rtol=0., atol=1e-12):
        raise ValueError("Biaxial loading requires at least one nonzero Fourier harmonic.")
    step, tolerance = settings["release_step"], settings["tolerance"]
    if not np.isfinite([step, tolerance]).all() or not 0 < step <= 1 or tolerance <= 0:
        raise ValueError("Require 0 < release_step <= 1 and tolerance > 0.")

    with threadpool_limits(limits=1):
        result = _solve_core_replacement(
            c, np.deg2rad(phi), E, nu, sv, sh, sz, R, alpha, El, nul, t,
            True, J, M, nr, nt, nb, float(step), float(tolerance), maxiter)

    profile = _full_liner_profile(result)
    wall_history = np.array([h["wall_mm"] for h in result["history"]])
    roof_history = np.array([h["roof_mm"] for h in result["history"]])
    iw, ir = int(np.argmax(np.abs(wall_history))), int(np.argmax(np.abs(roof_history)))
    axial = profile["N_compression_kN_per_m"]
    moment_angles = np.column_stack((profile["theta_start_deg"],
                                      profile["theta_end_deg"])).ravel()
    moments = np.column_stack((profile["M_start_kNm_per_m"],
                               profile["M_end_kNm_per_m"])).ravel()
    im, ia = int(np.argmax(np.abs(moments))), int(np.argmax(np.abs(axial)))
    summary = {
        "final_wall_mm": result["wall_mm"],
        "final_roof_mm": result["roof_mm"],
        "abs_final_wall_mm": abs(result["wall_mm"]),
        "abs_final_roof_mm": abs(result["roof_mm"]),
        "installation_wall_mm": result["installation_wall_mm"],
        "installation_roof_mm": result["installation_roof_mm"],
        "post_install_wall_mm": result["post_install_wall_mm"],
        "post_install_roof_mm": result["post_install_roof_mm"],
        "peak_abs_wall_mm": float(abs(wall_history[iw])),
        "peak_abs_roof_mm": float(abs(roof_history[ir])),
        "peak_signed_wall_mm": float(wall_history[iw]),
        "peak_signed_roof_mm": float(roof_history[ir]),
        "peak_wall_stage": int(result["history"][iw]["stage"]),
        "peak_roof_stage": int(result["history"][ir]["stage"]),
        "peak_wall_stage_progress": float(result["history"][iw]["stage_progress"]),
        "peak_roof_stage_progress": float(result["history"][ir]["stage_progress"]),
        "max_abs_axial_kN_per_m": float(abs(axial[ia])),
        "signed_axial_at_abs_peak_kN_per_m": float(axial[ia]),
        "max_abs_axial_segment_mid_deg": float(profile["theta_mid_deg"][ia]),
        "max_abs_moment_kNm_per_m": float(abs(moments[im])),
        "signed_moment_at_abs_peak_kNm_per_m": float(moments[im]),
        "max_abs_moment_theta_deg": float(moment_angles[im]),
        "min_axial_kN_per_m": float(np.min(axial)),
        "max_axial_kN_per_m": float(np.max(axial)),
        "min_moment_kNm_per_m": float(np.min(moments)),
        "max_moment_kNm_per_m": float(np.max(moments)),
        "converged": bool(result["converged"]),
        "final_relative_residual": float(result["equilibrium_residual"]),
        "stage_2_relative_residual": float(result["stage_relative_residuals"][2]),
        "maximum_iterations_in_history": int(max(h["iterations"] for h in result["history"])),
        "accepted_unloading_increments": int(sum(h["iterations"] > 0 for h in result["history"])),
        "step_reductions": int(result["step_reductions"]),
        "plastic_points_at_installation": int(result["plastic_points_at_installation"]),
        "plastic_points_final": int(result["plastic_points_final"]),
    }
    result.update(
        inputs=dict(zip(PHYSICAL_INPUT_NAMES, map(float, values))),
        derived_inputs=dict(sigma_h_MPa=sh, sigma_z_MPa=sz,
                            E_core_MPa=alpha * E, core_nu=nu,
                            effective_liner_E_MPa=result["effective_liner_E_MPa"]),
        numerical_settings=settings, summary=summary, liner_profile=profile,
        sigma_h_MPa=sh, sigma_z_MPa=sz, liner_thickness_m=t,
    )
    return result


def print_summary(result):
    """Print final results and separate construction-history peaks."""
    s = result["summary"]
    print("FINAL SUPPORTED TUNNEL")
    print("Signed radial displacement; negative = inward")
    print(f"  Wall (theta = 0 deg):  {s['final_wall_mm']:.4f} mm"
          f"   |u| = {s['abs_final_wall_mm']:.4f} mm")
    print(f"  Roof (theta = 90 deg): {s['final_roof_mm']:.4f} mm"
          f"   |u| = {s['abs_final_roof_mm']:.4f} mm")
    print("\nLARGEST RECORDED MOVEMENT OVER CONSTRUCTION")
    for name in ("wall", "roof"):
        print(f"  {name.capitalize()}: |u| = {s[f'peak_abs_{name}_mm']:.4f} mm"
              f"  (signed {s[f'peak_signed_{name}_mm']:+.4f} mm;"
              f" stage {s[f'peak_{name}_stage']},"
              f" progress {s[f'peak_{name}_stage_progress']:.3f})")
    print("\nFINAL LINER ACTIONS PER METRE OF TUNNEL LENGTH")
    print(f"  Maximum |N|: {s['max_abs_axial_kN_per_m']:.3f} kN/m"
          f"  (signed {s['signed_axial_at_abs_peak_kN_per_m']:+.3f};"
          f" segment centre theta = {s['max_abs_axial_segment_mid_deg']:.3f} deg)")
    print(f"  Maximum |M|: {s['max_abs_moment_kNm_per_m']:.3f} kN.m/m"
          f"  (signed {s['signed_moment_at_abs_peak_kNm_per_m']:+.3f};"
          f" theta = {s['max_abs_moment_theta_deg']:.3f} deg)")
    print(f"\nFinal relative equilibrium residual: {s['final_relative_residual']:.3e}")


def plot_liner_profiles(result):
    """Return a figure and axes for final N(theta), M(theta), without smoothing.

    Axial force is piecewise constant. Moment is drawn between both ends
    of every element, retaining duplicate shared-node observations.
    Moment signs are the native solver convention; no RS2 sign adjustment
    is applied. Absolute maxima are unaffected by a global sign reversal.
    """
    import matplotlib.pyplot as plt

    p = result["liner_profile"]
    edges = np.r_[p["theta_start_deg"], p["theta_end_deg"][-1]]
    angles = np.column_stack((p["theta_start_deg"], p["theta_end_deg"])).ravel()
    moments = np.column_stack((p["M_start_kNm_per_m"], p["M_end_kNm_per_m"])).ravel()
    with plt.rc_context({"font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False}):
        fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0), constrained_layout=True)
        axes[0].stairs(p["N_compression_kN_per_m"], edges, baseline=None,
                       color="#156082", linewidth=1.6)
        axes[1].plot(angles, moments, color="#156082", linewidth=1.6)
        axes[0].set_title("(a) Liner axial force")
        axes[1].set_title("(b) Liner bending moment")
        axes[0].set_ylabel("Axial force, N (kN/m; compression positive)")
        axes[1].set_ylabel("Bending moment, M (kN m/m)")
        for ax in axes:
            ax.set_xlabel("Polar angle, theta (degrees)")
            ax.set_xlim(0, 360)
            ax.set_xticks(np.arange(0, 361, 45))
            ax.grid(True, alpha=0.25)
        axes[1].axhline(0, color="0.45", linewidth=0.6)
    return fig, axes


def export_results(result, directory, *, save_plots=True):
    """Write inputs, summary, full-ring forces, and accepted displacement history.

    Existing result files are not overwritten. Choose a new directory for
    each calculation. Return a dictionary of the written file paths.
    """
    directory = Path(directory)
    names = ["inputs.json", "summary.json", "liner_profile.csv", "construction_history.csv"]
    if save_plots:
        names += ["liner_profiles.png", "liner_profiles.pdf"]
    for name in names:
        if (directory / name).exists():
            raise FileExistsError(f"Result file already exists: {directory / name}")
    directory.mkdir(parents=True, exist_ok=True)
    metadata = {
        "code_version": __version__, "core_mechanics_sha256": CORE_MECHANICS_SHA256,
        "physical_inputs": result["inputs"], "derived_inputs": result["derived_inputs"],
        "numerical_settings": result["numerical_settings"],
        "conventions": {
            "angle": "degrees counterclockwise from horizontal; wall=0, roof=90",
            "displacement": "mm; radial; negative inward; zero at Stage 1",
            "axial_force": "kN/m; compression positive; constant per liner element",
            "moment": "kN.m/m; native section sign; both element ends retained",
            "liner_extrema": "maximum absolute values in the FINAL supported state",
            "displacement_peaks": "maximum absolute values over ACCEPTED construction increments",
            "stage_progress": "progress within a stage, not RR or distance behind the face",
        },
    }
    with (directory / "inputs.json").open("x", encoding="utf-8") as stream:
        json.dump(metadata, stream, indent=2, allow_nan=False)
        stream.write("\n")
    with (directory / "summary.json").open("x", encoding="utf-8") as stream:
        json.dump(result["summary"], stream, indent=2, allow_nan=False)
        stream.write("\n")
    p = result["liner_profile"]
    columns = list(p)
    with (directory / "liner_profile.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(zip(*(p[key] for key in columns)))
    with (directory / "construction_history.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(result["history"][0]))
        writer.writeheader()
        writer.writerows(result["history"])
    if save_plots:
        import matplotlib.pyplot as plt
        figure, _ = plot_liner_profiles(result)
        figure.savefig(directory / "liner_profiles.png", dpi=300)
        figure.savefig(directory / "liner_profiles.pdf")
        plt.close(figure)
    return {name: directory / name for name in names}


# Example: 
# These are the only 11 physical inputs.
EXAMPLE_INPUTS = dict(
    c_MPa=0.5054000368239095,
    phi_deg=27.85560862946677,
    E_MPa=582.9806796892657,
    nu=0.2162300261913654,
    sigma_v_MPa=2.801339394139972,
    K=1.245556827202542,
    radius_m=3.0,
    alpha=0.25,
    liner_E_MPa=30000.0,
    liner_nu=0.20,
    liner_thickness_m=0.25,
)


def example():
    """Run the documented example, print results, export files, and plot N/M."""
    from datetime import datetime
    import matplotlib.pyplot as plt

    result = solve_tunnel(**EXAMPLE_INPUTS)
    print_summary(result)
    directory = (Path.cwd() / "tunnel_results" /
                 datetime.now().strftime("Run_%Y%m%d_%H%M%S_%f"))
    export_results(result, directory)
    print(f"\nResults saved to: {directory.resolve()}")
    plot_liner_profiles(result)
    plt.show()
    return result


if __name__ == "__main__":
    example()
