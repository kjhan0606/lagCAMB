# Positive-EH scalar operator with gravitating twin dust

Use the Python symbolic action with ordinary matter and call
`constrained_scalar_system(action, twin_dust=True)`. Set alpha and beta to
one. Supply a strictly positive constant `twin_mass` equal to the physical
twin density times b³ in the ordinary density normalization. Omitting
the switch retains the five-field reduction. A zero-mass sixth field
would have a singular kinetic term. The opposite-sign homogeneous
Fortran evaluator and the CAMB Boltzmann API remain separate.

Take cold single-stream twin particles labelled by uniform coordinate
position q. Write the longitudinal trajectory as
z = q − D sin(kq)/k. The coordinate number contrast is D cos(kq).
The proper density contrast amplitude is D − 2 zetahat − ellhat.
The conserved mass per coordinate volume C adds −CX to the homogeneous
Lagrangian at fixed particle labels. The energy constraint gains CX
and the right side of the log-lapse equation gains −CX. The linear
twin lapse coefficient gains −CX. Ordinary lapse reconstruction has
no direct twin source when the two metric lapses vary independently.

Expanding the proper-time action along each displaced trajectory and
averaging over q gives the additional quadratic coefficient

    C/4 [ b²/X (T − D'/k)² − X (phihat² + 2 phihat D) ].

The product of lapse and displacement comes from evaluating the lapse
at z rather than q. The shift and lapse variations feed momentum and
density back into the metric. With p = b²/X (T − D'/k), the number
equation gives p' = k X phihat. The independent synthetic expansion
checks the Fourier normalization. A mock kinetic operator checks the
two shift constraints and the ten- and twelve-column history paths.
The mock operator supplies no physical stability information.

The Grammar runner takes a full Git revision. It fixes equal conserved
coordinate masses at the initial slice by solving the energy constraint
again on each sign of Z. Equal masses are a test choice. The geometry
and radiation normalization follow the existing two fixtures. The
runner compares two and four integration steps at k = 10 through
tau = 0.001. It reports kinetic eigenvalues, geodesic and field residuals,
and ordinary and twin basis responses. Numerical success permits
negative kinetic directions. A stability claim requires separate
kinetic and gradient tests across the relevant range. Identity basis
data do not select primordial modes or set a cosmological power spectrum.
No lagRamses initial conditions are produced.
