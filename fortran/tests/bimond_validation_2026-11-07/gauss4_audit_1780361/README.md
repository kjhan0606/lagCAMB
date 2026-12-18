# Four-stage scalar integration on candidate 1

Grammar 1780352 ran revision 17b20fe. The calculation wrote gauss4.json,
then Slurm marked it failed because the runner also asked for nonexistent
per-step JSON files. Revision c41f474 corrected the manifest. The separate
job 1780361 verified the original source, eight unit tests and measurements
without modifying the parent directory.

The four-stage Gauss scheme was sampled at the same twelve times including
the interval endpoints. The relative difference between successive final
matrices fell from 0.002843 to 0.001189. On the common grid, however, the
maximum difference for two versus four steps was 0.2426. For four steps
the largest scaled original-equation residual was 0.4778 at time zero.
The derivative of the collocation polynomial also disagreed with the
stored initial rates there by 0.9993 in the normalized matrix measure.
Gauss nodes are interior, so exact initial values do not imply an exact
polynomial derivative at the initial boundary. The small linear solve
residual only tests the implicit stage equations.

The trajectory is unresolved. Do not use these matrices for transfer
functions or interpret endpoint agreement as evidence for stability.
