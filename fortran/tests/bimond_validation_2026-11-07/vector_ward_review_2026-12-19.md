# Unfixed vector gauge identity: independent review

Astra reviewed the construction in `verify_bimond_vector_ward.py` before
submission. For raw finite-k Euler-Lagrange equations E_P,E_S,E_Q,E_T, the
common transverse gauge identity is k(E_P+E_Q)-d(E_S+E_T)/dt=0. The
review confirmed each derivative coefficient and the spatially averaged
homogeneous-radiation action -a^3*kappa*rate^4*P^2/16. With the radiation
term omitted, the predicted unnormalized zero-derivative P residual for the
archived initial fixture is -k*a^3*kappa*rate^4/8, approximately -33.3333.
The code tests both the full identity and this deliberately omitted term.

The background contains ordinary dust, twin dust and homogeneous radiation.
Conserved transverse dust momenta drop out of the identity after their
conservation equations are imposed. This test does not audit off-shell dust
variations, radiation vorticity, anisotropic stress, a full cosmological
history, or transfer functions. Grammar job 1781091 was submitted at
revision `a4ecde3`; consult its actual state and result before asserting that
the identity passed numerically.
