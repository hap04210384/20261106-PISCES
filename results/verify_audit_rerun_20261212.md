# Core-80 determinism audit (rerun of 12 December 2026 vs first screen of 5-6 December 2026)

- Rerun: GPU-exclusive idle host, same `gbm_router` Release build, same GBM1 bitmaps as the
  first screen; per-species phase timers (calibration / SIMT / BMMA / sort / IO) and md5 of the
  bitmap and the emitted pairs file. Resumable driver: `scripts/rerun_core80_20261212.py`.
- Criterion: per-species `emitted` and `tiles` identical across runs; bitmap and pairs md5 identical.
  Comparison: `scripts/compare_rerun_vs_1206.py`.

| Item | Result |
|---|---|
| Species completed in both runs | 80 |
| emitted/tiles mismatches | 0 |
| Missing / extra in rerun | 0 / 0 |

Timing fields are different protocols and are NOT comparable across runs
(first run `count_s_clean` = whole-invocation wall-clock of one `gbm_router --count` call;
rerun `total_s` = in-process total that includes candidate IO):

| Timing field | first run count_s_clean total | rerun total_s total |
|---|---|---|
| 80 species | 479.2 s | 1126.1 s |

Audit-rerun phase totals (per-species rows in `species_audit_rerun_20261212.csv`):
calibration 57.7 s, SIMT engine 14.7 s, BMMA engine 14.5 s, candidate sorting 25.2 s,
candidate IO 1020.4 s, internal total 1126.1 s; 762,275,227 emitted candidate pairs over
429,797,473 counted tiles and 76,239 genomes. Candidate IO is 91% of the internal total:
at this scale the exact screen is I/O-bound, not compute-bound.
