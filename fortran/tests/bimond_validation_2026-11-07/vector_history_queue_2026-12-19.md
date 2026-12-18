# Vector-history queue and partial results

On Grammar, 1780845 checks time derivatives and 1780942 depends on its
success to check the actual bordered equations. Job 1781033 was a pending
history calculation dependent on 1780942. Before it began, it was replaced
by 1781055 at revision `4708c5d`, which preserves the same `afterok:1780942`
dependency and resource request while saving completed 2-, 4- and 8-step
histories separately. The replacement was prepared first; only the old
pending job was cancelled. `sacct` reports 1781033 cancelled, while 1781055
is pending on 1780942. No running job was cancelled.

The final completion marker requires all three refinements and verified input
hashes. If the new job reaches a time limit, its partial JSON files can be
inspected with the pinned revision and input manifest, but they do not
establish convergence or authorize a transfer function.
