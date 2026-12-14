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

## Exponential RAR as an exact target

Use x = g_bar/a0, λ = g_dagger/a0, t = sqrt(x/λ) and c = 1 or 2.
The exponential RAR gives e = x/(exp(t) − 1). Substitution gives

    A = [2 sinh(t/2)/t]²
    D = exp(t) (A − λ/c) + λ/c
    M_t/M_b = 1 − λ/D.

A physical inverse requires 0 < e < c and D ≥ λ. The latter condition
also implies the former since D = [(exp(t) − 1)/t]² (1 − e/c).
Where D ≥ λ, A − λ/c ≥ λ (1 − 1/c) exp(−t) ≥ 0. A increases
strictly for t > 0. Hence D increases strictly from any feasible
point towards larger t. Outside the baryon distribution t decreases
outwards, so the required mass at a feasible inner radius exceeds
the required mass at any feasible outer radius. A nonnegative twin
density cannot give exact agreement at two distinct exterior radii.

At λ = 1 the required mass fractions are asymptotic to x/12 and
sqrt(x)/2 for c = 1 and 2 respectively. Even without twins the
fractional acceleration excess over the empirical fit tends to
zero as x/24 and sqrt(x)/4 respectively. Exact mismatch therefore
does not imply a detectable signal. The result concerns the analytic
fit under isolated spherical symmetry, without observational scatter.

## Finite precision in circular speed

At any finite set of exterior radii define the signed residual
h_i(f) = sqrt(g_i(f)/g_RAR,i) − 1 for a twin mass fraction f.
Each residual decreases strictly with f. Clipping f at one preserves
shell ordering and improves all super-unit fractions with real speeds.
The preferred fraction at each radius is the exact inverse if feasible
and zero otherwise. The preferred fractions decrease weakly outwards.

A constant enclosed twin mass minimizes the largest absolute fractional
speed error over all nonnegative shell masses. To find a minimizer,
bisect max_i h_i(f) + min_i h_i(f) on [0,1]. If the sum at zero is
nonpositive, the most negative residual already limits the fit.
Otherwise the two extreme residuals balance at the root. The positive
extreme then occurs inside the negative extreme by the ordering of
preferred fractions. A strict improvement would need a larger fraction
inside and a smaller fraction outside. Shell positivity rules out the
improvement. A constant enclosed mass does not require constant density.

At equal acceleration scales the leading zero-twin speed offsets are
x/48 and sqrt(x)/8 respectively. A small twin fraction adds −f/4 at
leading order. For two radii differing by a factor of two, the outer
acceleration is one quarter of the inner x. The minimax residual is half
the difference of the zero-twin offsets to leading order, giving x/128
and sqrt(x)/32. The independent regression checks the full nonlinear
solution by testing squared speed intervals just above and below the
optimum with unrestricted nonnegative shell increments.
