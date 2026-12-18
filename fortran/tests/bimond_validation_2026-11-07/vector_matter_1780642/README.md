# Transverse dust action tests

Grammar job 1780642 tested revision `325689d`: all three tests passed.
An independent expansion of the relativistic point-particle action agrees
with the ordinary and twin pressureless transverse dust coupling. The
transverse displacement has unit label-space Jacobian, and the action is
invariant under the common spatial gauge shift. The two canonical momenta
are independent. These are action-level identities, not a coupled
matter-gravity evolution or a vector stability result.

Job 1780635 at revision `660bd05` failed one test because it compared
algebraically equal SymPy expressions by structural equality; the other two
tests passed. Revision `325689d` compares the momentum identities after
algebraic simplification. The original job output remains on the cluster.
