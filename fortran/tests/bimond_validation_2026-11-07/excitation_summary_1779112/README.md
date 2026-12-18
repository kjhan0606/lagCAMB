# Zero initial density rates leave growing solutions in all 48 spectra

Grammar 1779112 at 2edc7dc checked [1779040](../excitation_1779040/)
against the [earlier dust calculation](../fixed_dust_1778979/). It
matched all 672 roots and verified the fastest modes' response
magnitudes. It also checked the stored initial vectors for unit
length and the two twin identities. The original run checked all
three constraints at working precision before decimal serialization.

| Internal k | Resolved fastest roots | Candidate backgrounds | Range of norm of wP |
|---:|---:|---:|---:|
| 10 | 12 | 12 | 0.01668–0.89292 |
| 100 | 14 | 12 | 0.03565–0.95670 |
| 1000 | 14 | 12 | 0.21687–0.98331 |
| 10000 | 12 | 12 | 0.29330–0.99641 |

Conjugate roots count separately. They do not double the number of
candidate backgrounds. The smallest scaled separation in the complex
plane was 0.0462. The smallest absolute overlap of unit left and right
eigenvectors was 0.000397. The maximum normalized constraint residual
was below 7.5e-90 in the original calculation. No peak was flagged as
clustered or unresolved.

The three conditions alone cannot suppress all growing solutions.
The magnitudes depend on the state normalization. They are neither
probabilities nor amplification factors. These local coefficients
do not supply an evolving radiation-era background. A cosmological
test must derive a regular initial perturbation, evolve the coupled
system and examine its projection on the matter variables. These
results do not authorize a transfer function for zoom initial data.
