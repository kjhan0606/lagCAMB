# Spherical twin mass required by a prescribed RAR

Use only the static spherical forces in camb/bimond_history.py with
regular central flux, nonnegative sources and no external field.
Let a = G M_b/(a0 r²) and b = G M_t/(a0 r²) for enclosed baryonic
and twin masses. The dimensionless signed excess e = g/a0 − a satisfies

    a − b = e |e| / (1 − |e|/c),   |e| < c.

The positive Einstein–Hilbert rational interaction has c = 2.
The opposite-sign simple ν branch has c = 1. Each branch predicts
a strictly decreasing ordinary acceleration as b increases at fixed a.

For the simple branch without twins, e² = a(1 − e). Requiring the
same ordinary acceleration on the rational branch gives

    M_t/M_b = e/(2 − e) = sqrt(a/(a + 4)).

Write p = d ln M_b / d ln r wherever M_b is positive and differentiable.
The logarithmic slope of the required twin mass equals
[(a + 6)p − 4]/(a + 4). Nonnegative twin density therefore requires
p ≥ 4/(a + 6). In the low acceleration limit the threshold tends
to 2/3. Outside a compact baryon source the slope p vanishes. The
required enclosed twin mass then falls with radius, precluding an
exact match even at two distinct exterior radii. The result assumes
the same a0 and baryon profile. The target is the simple ν law,
not the empirical RAR fit or an observed disc.

For independent acceleration intervals, camb/bimond_shells.py
inverts each interval, intersects with nonnegative mass, and propagates
the smallest allowed enclosed mass outwards. A conflict proves the
failure of a nondecreasing sequence within the stated numerical
tolerance. A feasible sequence allows nonnegative mass increments
between sampled radii without constraining the density within each
shell. The tests use an idealized exterior mass of unity at radii
1, 2 and 4. The exact target fails at the first two radii. Allowing
±0.05 a0 at all three radii admits a solution. The width illustrates
sensitivity and carries no observational calibration.

A spherical mass profile alone does not determine a velocity
distribution, cosmological initial modes or stability. No scalar
transfer or galaxy simulation follows from the local comparison.
