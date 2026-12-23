# Supported-tunnel verification dataset

[Download Tunnel_Support_Verification_1000.xlsx](Tunnel_Support_Verification_1000.xlsx?raw=true)

This workbook accompanies **Semi-Analytical Fourier–Legendre Model for Elastoplastic Tunnel–Support Interaction Under Biaxial Loading**. It contains all **1,000 paired supported-tunnel verification cases**, representing **200 ground/stress parameter sets**. Every case has converged RS2 reference results and a successful proposed-method calculation.

## Workbook contents

| Sheet | Contents |
|---|---|
| Readme | Response definitions, units, construction stages, weighting, and interpretation of stored errors |
| Cases | 1,000 rows of physical inputs, RS2 outputs, proposed-method predictions, errors, and convergence diagnostics |
| Accuracy | Overall accuracy for eight response targets, with both per-model and equal-ground weights |
| By_Alpha | Final-response accuracy grouped by replacement-core stiffness ratio |
| By_Thickness | Final-response accuracy grouped by liner thickness |
| Ground_Coverage | Number of cases for each ground set and its total equal-ground weight |
| Parameter_Ranges | Observed ranges of the eleven physical inputs |
| Data_Dictionary | Definitions and units for every Cases column |
| Settings | Numerical controls, mechanical assumptions, and source-file fingerprints |

## Using the data

Each row in `Cases` is a matched RS2 / proposed-method calculation. `model` is the unique case identifier; `ground_id` links support variants sharing the same ground and in-situ stresses. Unprefixed response columns contain RS2 references; columns beginning `gal_` contain the corresponding proposed-method responses or solver diagnostics. All 1,000 original paired cases and their scientific values are retained. Local file paths and run-management fields have been omitted.

The eleven physical inputs are ground cohesion, friction angle, Young's modulus and Poisson ratio; vertical stress and horizontal-to-vertical stress ratio; tunnel radius; replacement-core modulus ratio `alpha`; and liner Young's modulus, Poisson ratio and thickness. The workbook also records derived stresses, core properties and fixed assumptions.

The three stages are initial stress, elastic core replacement, and core removal with installation of a stress-free elastic liner. `alpha = E_core/E_ground`; it is not a percentage of stress release.

The four primary responses are final wall and roof displacements, maximum absolute liner axial force, and maximum absolute liner bending moment. Final displacements are **total Stage 3 movements relative to the initial stage**, in mm; negative radial values indicate inward movement. Wall refers to horizontal movement at `(R, 0)` and roof to vertical movement at `(0, R)`. Installation values are Stage 2 totals; post-installation values are Stage 3 minus Stage 2. These final displacements are distinct from the largest movement over all construction increments.

Liner maxima are reported in **kN/m** and **kN m/m**, respectively, per unit tunnel length. Axial-force and moment maxima need not occur at the same angular location. Complete nodal displacement fields and complete liner-force/moment profiles for all 1,000 cases are not included in this scalar verification archive.

## Accuracy and weights

Errors are `proposed - RS2`. An `abs_error` is its absolute value. A `relative_error_pct` is the **signed** quantity `100 * (proposed - RS2) / abs(RS2)`; its absolute value is used in MAPE.

Percentage errors are omitted where the reference magnitude is below 0.1 mm for displacement, 1 kN/m for axial force, or 1 kN m/m for moment. Absolute-error metrics still use all comparable cases. `n_for_relative` gives the number of cases retained for MAPE. Values in percentage columns are already in percent, not fractions.

Support combinations are unevenly represented across ground sets. The workbook therefore retains two summaries:

- **Per model:** every model has equal weight.
- **Equal ground:** every ground set has equal total weight. For the overall dataset, an individual case has weight `1/(200 * n_g)`, where `n_g` is the number of cases for its `ground_id`. Ground weights are recomputed within each grouped summary.

MAE is the weighted mean absolute error; RMSE is the square root of the weighted mean squared error; bias is the weighted mean signed error. R2 is one minus the weighted squared error divided by the weighted variance of the RS2 reference. MAPE is the weighted mean absolute relative error, with weights renormalized after excluding references below the specified floor.

The equal-ground MAPE values for the four final responses are **1.4200%** (wall), **1.5419%** (roof), **2.6098%** (axial force), and **14.3587%** (moment).

This is a **frozen verification archive**. Changing a cell does not rerun either solver or recalculate the stored accuracy tables. Numerical values retain the source precision; displayed decimal places do not indicate rounding of the stored data.

## Provenance and checks

Public data prepared on 23 December 2026 from the completed verification workbooks. All physical inputs and RS2 scalar responses were checked against the original RS2 results workbook. All per-case errors and all overall and grouped accuracy metrics were independently recomputed and checked before publication. Neither RS2 models nor proposed-method calculations were rerun or fitted during this data preparation.

Source fingerprints (SHA-256):

```text
Galerkin_RS2_Comparison.xlsx
d2cd8ddb92e22482d7bb282bec944b5a31b7ece665f8b325bd9919bbbb5e127d

RS2_Supported_Results.xlsx
eb1f8251e7288bbdf172cc80a79c33b8da767a088f7de010acdd9069becb8b01
```

The workbook records the original comparison solver's numerical settings. The separate public Python implementation and its usage instructions are available in the repository root. Verification against RS2 concerns the investigated numerical conditions and does not constitute validation against field measurements.
