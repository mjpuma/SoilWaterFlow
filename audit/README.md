# SoilWaterFlow uptake and stress verification

Tested at 7f803090d17c51cb42640b0a40f6e1de0985e40c. This audit leaves the solver and demonstration unchanged.

## Reproduce

Use Linux, GNU Fortran (tested with 14.2), Python, NumPy and Numba. From the repository root run

```sh
export PYTHONPATH=src
sh audit/parity.sh
sh audit/stress.sh
python audit/uptake.py
python audit/shared.py
```

The stress script inserts a single diagnostic write into a temporary source copy. The uptake script calls the compiled single-plant TRANSPIR routine through the GNU Fortran ABI and compares its layer outputs with the Python routine at 50% cover. The bisection test uses the same constitutive parameters with an independent solution for plant head. The tests target the specific single-material example. They do not establish equivalence for arbitrary inputs.

## What matches, and what does not

The original Burkea example uses centimeters and days. All eight files (pl1–pl4, anm, ic, out, fort.2) match byte for byte. The Python step counter ends at 202687. Fortran recorded 202686 accepted steps covering 399.998 days. The legacy stopping condition leaves a partial final day. The comparison excludes empty stress files.

[MASBAL](../legacy/fortran/MASBAL.FOR#L136) integrates extraction over dt. [PLANT1D](../legacy/fortran/PLANT1D.FOR#L232) passes that amount to [STRESSONE](../legacy/fortran/STRESSONE.FOR#L46), which compares it with a rate. At full demand with dt = 0.002 day this gives 0.998 stress instead of zero. The diagnostic runs after convergence and does not drive uptake. [PPRINT](../legacy/fortran/PPRINT.FOR#L65) converts the amount to a rate correctly.

| Diagnostic over accepted steps | Time-weighted mean stress | Days above 0.8 |
|---|---:|---:|
| Original static variable | 0.999195 | 399.998 |
| Recomputed with consistent units | 0.595660 | 185.185 |

These are reconstructed from the scalar at each step, independent of Fortran's excursion bookkeeping. With positive demand use max(0, 1 − amount/(dt × potential rate)). Define zero demand separately. The daily Python deficit already uses matching units. It can be slightly negative (minimum −0.0000268 in the tested mixture runs) due to the secant tolerance. Bound the reported diagnostic and retain raw fluxes for conservation checks. Daily ratios cannot recover subdaily excursions.

## Plant hydraulics and layering

For fixed layer heads, each plant solves for one head shared across its roots. At the wilting limit the positive uptake capacities sum to the maximum available supply. If that exceeds demand, raise the plant head until uptake equals demand. Dry layers cannot receive reverse root flow. Within each nonlinear iteration, both crops see the same bulk soil state. The sum of their sinks enters the Richards residual. The next iteration updates both. Root hydraulic conductances and demand are each proportional to cover. Therefore, at fixed bulk head, changing cover scales extraction without changing the plant head for positive cover. Competition enters through bulk soil depletion.

Five uniform and 500 seeded heterogeneous profiles per crop gave zero measured layer and total difference against half the compiled Fortran flux. Maximum discrepancy against bisection was 0.0000173 mm/day in crop totals and 0.00000177 mm/day per layer. Fortran warns on secant exhaustion while Python silently returns the last iterate. A convergence flag would improve diagnostics.

| Saturation above / below 700 mm | Maize | Sorghum | Combined uptake above 700 mm |
|---|---:|---:|---:|
| 0.40 / 0.40 | 0.807 | 1.900 | 2.045 |
| 0.17 / 0.60 | 0 | 0.825 | 0 |
| 0.60 / 0.17 | 2.250 | 1.542 | 3.792 |

Instantaneous mm/day at fixed 50/50 cover. In the three Pages seasons reversing crop order changed no daily uptake. Splitting maize into identical 27/73 populations changed daily totals by at most 1.1 × 10⁻¹⁴ mm. Reducing maximum dt from 0.05 to 0.005 day changed seasonal crop totals by less than 0.083 mm.

## A test for shared resistance

[shared.py](shared.py) is a deliberately simplified single homogeneous layer. Let H be bulk head, Wᵢ the limiting plant head, Dᵢ full-cover demand, cᵢ cover, and Rᵢ the integrated full-cover resistance. Split a common resistance B from every pathway, where 0 ≤ B ≤ min(soil resistance). Total uptake Q produces a common drop BQ. Each branch carries

$$q_i=c_i\min\left(D_i,\max\left(0,\frac{H-BQ-W_i}{R_i-B}\right)\right),\qquad Q=\sum_i q_i.$$

The right side of the total equation is continuous and nonincreasing, so bisection gives a unique total. At full monoculture cover Q = qᵢ and the two drops add to Rᵢqᵢ. Thus every choice of B preserves the monoculture response. B = 0 reproduces the current parallel pathways in this limit.

| Fraction of smaller soil resistance shared at S = 0.35 | Maize | Sorghum | Total mm/day |
|---|---:|---:|---:|
| 0 | 0.184 | 1.013 | 1.197 |
| 0.5 | 0.078 | 1.165 | 1.243 |
| 1 | 0 | 1.407 | 1.407 |

This counterexample shows why monoculture agreement and mass closure cannot identify mixed uptake. B is hypothetical. Estimation would require root spacing, species-specific root length density and simultaneous species uptake or plant potential observations. Do not add a common resistance on top of the calibrated totals without accounting for double counting.

## Parameter sensitivity

[Chapter 2, Eqs. 2.22–2.23 and Tables 2.4–2.5](https://www.columbia.edu/~mjp38/Main/Publications_files/Puma_2006_Dissertation.pdf) documents the study underlying [Puma et al. (2007)](https://doi.org/10.1007/s11242-006-9057-4). Values below come from the dissertation. The archived Burkea example is a different parameter set.

| Parameter | Bouteloua | Prosopis |
|---|---:|---:|
| Limiting head, m | −408.2 | −327 |
| Threshold head, m | −10.2 | −12.2 |
| Root depth, m | 0.3 | 1.5 |
| Root beta shape | 1.3, 4 | 1.1, 2.7 |
| Daily maximum ET minus E, mm/day | 3.6 | 4.22 |
| Compensation factor | 2 | 2 |
| Saturated conductivity, mm/day | 330 | 822 |
| Entry head, mm | −70 | −71.8 |
| Retention exponent | 4.98 | 4.9 |

At zero bulk head, the model resistance construction gives maximum uncapped uptake divided by demand equal to 1/frac. Thus frac = 0.8 gives 1.25. This varies compensation independently of the threshold constraint. The Pages saturation choices imply limiting potentials of −2.45 and −8.68 MPa. These are uncalibrated. [Comparative leaf measurements](https://pmc.ncbi.nlm.nih.gov/articles/PMC396914/) are useful checks but measured minima and a fitted limiting plant head have different meanings.

Seasonal difference in total transpiration (mm) between the original root architecture and giving both plants the maize root distribution, using the same threshold and compensation settings within each pair:

| Parameter experiment | Dry | Middle | Wet |
|---|---:|---:|---:|
| Pages defaults | 22.82 | 35.60 | 30.17 |
| Both crops use maize threshold heads | 8.58 | 23.69 | 17.12 |
| Both use compensation 2 with original heads | 21.62 | 33.68 | 28.37 |

Root depth and shape change together. The contrast is a whole-profile effect. The three seasons illustrate sensitivity and do not provide population estimates. Keep initial saturation at 0.40 for these comparisons. Prioritize joint calibration of potential demand, threshold heads, compensation and belowground density against species-resolved measurements before interpreting a mixture advantage.
