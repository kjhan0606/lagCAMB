# Relative density evolution in a local BIMOND solution

Grammar job 1804323 compared two long-wavelength modes at dimensionless wavenumbers 0.01 and 0.001. Both start with matched ordinary and twin density perturbations in the sense that S = δt − R δo vanishes, where R = V/U is the background expansion-rate ratio. The diagnostic uses the [matched perturbations](../matched_densities_1803432/) and recovers R from the [reference solution on the same background](../dilation_history_1803348/).

In dimensionless ordinary dust time τ = H_ref t, from 0 to 0.004, R increases from 0.5 to 0.51146807. Using endpoint means, the exact difference is ΔS = (Δδt − mean(R) Δδo) − mean(δo) ΔR. At k = 0.01 the two terms are −1.20709 × 10⁻⁹ and −1.38790 × 10⁻⁶. At k = 0.001 both amplitudes are about 100 times smaller. The term proportional to ΔR accounts for 99.9131 percent of the signed change for both modes in the chosen gauge. Using either endpoint convention changes the fraction by less than 0.00047 percentage points.

The split depends on the time slicing and averaging convention. The calculation tests a short interval and does not supply a primordial growing mode or cosmological transfer functions.

Reproduce the reported numbers from archived inputs with

```sh
python3 measure.py ../dilation_history_1803348/dilation_history.json ../matched_densities_1803432/matched_densities.json /tmp/bimond-clock-budget.json
```
