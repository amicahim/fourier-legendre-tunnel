# Fourier–Legendre tunnel–support model

Python implementation accompanying the manuscript **Semi-Analytical Fourier–Legendre Model for Elastoplastic Tunnel–Support Interaction Under Biaxial Loading**.

The model calculates staged interaction between elastoplastic ground and an elastic liner under biaxial loading, using an infinite-domain Fourier–Legendre ground representation, local Mohr–Coulomb updates, and an elastic beam liner.

## Installation

Install the required packages in your Python environment:

```bash
python -m pip install -r requirements.txt
```

The dependency versions used for the numerical checks are recorded in `requirements-tested.txt`. Those checks used Python 3.12.16. No RS2 installation or RS2 licence is required to run this implementation.

## Run the example

Edit the `EXAMPLE_INPUTS` dictionary near the bottom of `fourier_legendre_tunnel.py`, then run:

```bash
python fourier_legendre_tunnel.py
```

In Jupyter, place the file alongside the notebook and run:

```python
%run fourier_legendre_tunnel.py
```

The example prints a result summary, displays the final liner axial-force and moment distributions, and saves data and figures in a new folder under `tunnel_results`.

## Eleven physical inputs

| Argument | Meaning | Unit |
|---|---|---|
| `c_MPa` | Ground cohesion | MPa |
| `phi_deg` | Ground friction angle | degrees |
| `E_MPa` | Ground Young's modulus | MPa |
| `nu` | Ground and replacement-core Poisson ratio | dimensionless |
| `sigma_v_MPa` | Initial vertical compressive stress | MPa |
| `K` | Initial horizontal-to-vertical stress ratio | dimensionless |
| `radius_m` | Tunnel and idealized liner centreline radius | m |
| `alpha` | Replacement-core modulus ratio, E_core/E_ground | dimensionless |
| `liner_E_MPa` | Liner Young's modulus | MPa |
| `liner_nu` | Liner Poisson ratio | dimensionless |
| `liner_thickness_m` | Liner thickness | m |

The initial horizontal and out-of-plane stresses are both set to `K * sigma_v_MPa`. The replacement core has `E_core = alpha * E_MPa` and the same Poisson ratio as the ground. Alpha describes fictitious core stiffness, not a percentage of stress release or a distance behind the tunnel face.

## Import from another script or notebook

```python
from fourier_legendre_tunnel import (
    EXAMPLE_INPUTS, solve_tunnel, print_summary,
    plot_liner_profiles, export_results,
)

inputs = dict(EXAMPLE_INPUTS)
inputs['alpha'] = 0.25
inputs['liner_thickness_m'] = 0.25

result = solve_tunnel(**inputs)
print_summary(result)
figure, axes = plot_liner_profiles(result)
export_results(result, 'my_tunnel_results')  # Choose a new folder for each run.
```

Importing the module does not run a calculation or create files.

## Responses and saved files

- Final signed wall and roof radial displacements, and their absolute magnitudes, in mm.
- Largest absolute wall and roof movements over the accepted construction increments, with their stage and signed value.
- Final full-circumference liner axial-force distribution in kN/m, positive in compression.
- Final full-circumference liner bending-moment distribution in kN·m/m, retaining the solver's native section sign convention.
- Maximum absolute final liner axial force and bending moment, including their locations.
- Construction history and convergence diagnostics.

Final displacements are total movements relative to the initial stage. They are reported separately from construction-history peaks, which can occur before the final supported state. Liner profiles and maxima refer to the final supported state. Both moment values at each shared element node are retained without averaging. An axial-force peak location is reported at the element midpoint because the recovered force is constant within that element.

The output folder contains `inputs.json`, `summary.json`, `construction_history.csv`, `liner_profile.csv`, `liner_profiles.png`, and `liner_profiles.pdf`. Existing result files are not overwritten.

## Mechanical scope and numerical settings

The formulation assumes a circular tunnel, homogeneous isotropic ground, small-strain plane strain, quarter symmetry, and perfectly plastic Mohr–Coulomb response with zero shear dilation and tensile strength. The continuous elastic Euler–Bernoulli liner is fully bonded to the ground. Its symmetry-end rotations are zero; the adopted plane-strain liner stiffness uses `liner_E_MPa / (1 - liner_nu**2)`.

Stage 1 establishes the initial stresses. Stage 2 releases the original core prestress while retaining a stress-free elastic replacement core. Stage 3 installs the liner stress-free, removes the core, and releases its saved reactions incrementally while preserving the ground plastic history. Liner action depends on movement after installation.

The supplied numerical settings are 18 radial terms, angular harmonics 0, 2, ..., 16, 72 × 64 integration points per quarter, and 96 liner segments per quarter. The maximum increment is 0.025 within each unloading stage, the equilibrium tolerance is 1e-7, and the iteration limit is 40 before step reduction. These controls are separate from the eleven physical inputs. Failed equilibrium or constitutive updates raise an exception instead of returning a final prediction.

## Verification dataset

[Download the 1,000-case verification workbook](data/Tunnel_Support_Verification_1000.xlsx?raw=true).

The Excel workbook contains all 1,000 paired supported-tunnel cases: physical inputs, RS2 results, proposed-method predictions, case errors, overall and grouped accuracy metrics, numerical settings, and a data dictionary. Both per-model and equal-ground summaries are provided. See [the dataset documentation](data/README.md) for units, weighting, response definitions, and provenance.

## Manuscript

**Semi-Analytical Fourier–Legendre Model for Elastoplastic Tunnel–Support Interaction Under Biaxial Loading**.

Publication and citation details can be added when available.

## Licence

This code is distributed under the [MIT License](LICENSE).
