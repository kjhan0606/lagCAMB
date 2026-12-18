# Bordered scalar evolution on a background with a shift pole

Grammar 1780029 ran revision `7abf7cc` at k = 10000 for the archived
candidate 1 background. The original shift coefficient changes sign
within the interval. The bordered system does not divide by that
coefficient. At two regular sampled times on opposite sides of the pole,
its field equations agree with the reduced equations to relative errors
below 2e-79 at 80 decimal digits. The maximum bordered matrix condition
number along the sampled trajectories is about 5.58e16.

The two-stage collocation runs use one and two time steps. Their final
basis matrices differ by 1.0407% in the reported normalized norm. The
maximum normalized shift-constraint residual rises from 3.92e-5 to
8.16e-5, and the maximum relative midpoint defects are 0.145 and 0.221.
The relative norms and state variables are defined by the producing
script and are coordinate dependent.

The job reached the endpoint without dividing by the shift coefficient,
but the coarse histories do not establish time convergence or accurate
constraint preservation. The result is not a primordial mode, a stable
cosmology or a transfer function. Subsequent work must refine the time
integration and check the original gauge-fixed field equations.
