# Local release checks
- pytest: 4 passed.
- Both reviewer scripts rerun independently; S12–S18 matched archived CSVs with relative tolerance 1e-7 and absolute tolerance 1e-8 (including missing values).
- Original concentration holdout RMSE: Hill–Bliss 6.693708, interaction 2.320794, direct linear 2.885626 pp. Hill–Bliss MAE 5.534594 rounds to 5.53, not the older audit target 5.54; verify manuscript rounding before publication.
- Full run_all invocation timed out during legacy bootstrap; no end-to-end pass claimed. Core outputs and heldout benchmarks ran separately. Optional GEO/CTD not rerun.
- S10/S11 now included as supplied; not independently regenerated. S4 is the previously misnumbered paired-comparison CSV. No values invented.
