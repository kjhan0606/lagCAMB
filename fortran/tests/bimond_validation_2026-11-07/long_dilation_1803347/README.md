# Initial response to a common spatial dilation

On trial background zero we give both spatial metrics a unit logarithmic dilation and set the initial scalar rates to zero. The twin coordinate number contrast is three, so the twin proper-density contrast is zero after subtracting the spatial volume perturbation. The radiation scalar and its initial rate perturbation both vanish. The ordinary proper-density contrast follows from the lapse equation. The amplitude fixes the normalization of a linear basis perturbation.

| Dimensionless k | Ordinary density contrast | Twin minus common-time dust contrast |
| ---: | ---: | ---: |
| 0.1 | 2.08280 × 10⁻² | −1.04140 × 10⁻² |
| 0.01 | 2.08280 × 10⁻⁴ | −1.04140 × 10⁻⁴ |
| 0.001 | 2.08280 × 10⁻⁶ | −1.04140 × 10⁻⁶ |
| 0.0001 | 2.08280 × 10⁻⁸ | −1.04140 × 10⁻⁸ |

The right column is δₜ − (V/U)δₒ in the shared coordinate time, with V/U = 0.5 initially. Over the four wave numbers both the ordinary contrast and this relative density scale as k². The longitudinal current difference has magnitude below 10⁻⁸⁰ in the 80-digit reconstruction. The initial second time derivatives of the ordinary, twin transverse, and twin longitudinal curvature perturbations also scale as k². Their coefficients are −5.64896, −4.20101, and −3.59550, respectively, in the dimensionless time of the trial background. Both precision runs pass the lapse and dynamical equation checks. A vanishing initial relative density at leading order in k is consistent with a common large-scale dilation. A single initial slice does not establish a primordial growing mode, demonstrate stability over cosmic time, or give transfer functions at redshift 99.

Job 1802978 failed before producing any physical measurement because the decimal wavenumber was rounded at different precisions for operator evaluation and density reconstruction. After correcting the precision handling, Grammar job 1803347 completed at revision 5f4c000. Job 1803348 uses the verified input, the same initial perturbation at k = 0.01 and 0.001, and a common integration interval of 0.004 in dimensionless time. It replaces cancelled dependency 1803115. The archived files reproduce the output manifest locally. The input manifest refers to the original Grammar working directory.
