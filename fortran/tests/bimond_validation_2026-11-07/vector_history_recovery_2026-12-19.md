# Vector history job recovery

Job 1781055 failed immediately at the source-archive step: its pinned revision
`4708c5d` did not include `vector_bordered_1780977/unittest.log`. The original
log was present in the isolated 1780977 run, and its SHA-256 matched that
run's artifact manifest. Revision `49ee4f6` explicitly adds this ignored log
to the repository. No 1781055 vector evolution ran, and its outputs remain
in place. Replacement job 1781597 uses the corrected revision.

The same missing file affected the not-yet-started retuned-growth submission
1781539. After checking that no pending job depended on it, that job was held.
Replacement 1781585 was submitted with the same `afterok:1781519` dependency
and corrected revision, then 1781539 was cancelled and the replacement was
released. The preceding chain `1781477 -> 1781519` was preserved. Existing
running jobs were not cancelled.
