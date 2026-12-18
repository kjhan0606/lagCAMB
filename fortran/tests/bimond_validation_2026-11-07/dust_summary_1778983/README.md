# Growth across the sampled scalar spectrum

Grammar 1778983 at a3af203 verified the source and output digests of
[1772709](../fixed_spectrum_1772709/). The zero-based candidate number
follows spectrum.json. The script checked all 672 normalized quadratic
residuals against 1e-28. At each k it counts eigenvalues whose real part
in units of k exceeds 1e-22 times max(1, absolute peak real part).
Conjugate eigenvalues are counted individually.

| Internal k | Candidates with growth | Growing eigenvalues per candidate | Candidates with an oscillatory fastest mode |
|---:|---:|---:|---:|
| 10 | 12/12 | 3–7 | 0 |
| 100 | 12/12 | 4–8 | 2 |
| 1000 | 12/12 | 3–8 | 2 |
| 10000 | 12/12 | 3–8 | 0 |

The peak classification uses the largest absolute imaginary part among
tied eigenvalues, with threshold 1e-20 in the scaled generator. The
cases use different local coefficients. The four samples establish
neither a continuous instability band nor the asymptotic principal
symbol. Growth can include ordinary gravitational evolution. These
spectra alone cannot establish excitation by specified initial data,
projection onto the ordinary density, or growth along a background
trajectory. The values of k have no assigned observational units.
