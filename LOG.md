# Log

## 2026-12-11

- Prior-work check: Hemmelgarn, Moskovitz & Vida 2026 (arXiv 2604.22986) sort GMN/LO-CAMS meteors into ML
  hardness classes A-K and report class shares per shower, but compute no per-shower pressure and test no
  scaling law. Their classes are used as known answer K3.
- D: had 4 GB free and the GMN catalogue is 3 GB of text, so `src/fetch.py` streams each year and writes
  only 31 columns to parquet in 200k-row chunks (the first version built one dict per row and would have
  run out of RAM on the 800 MB years).
- Column positions checked by hand against the 2019 header and the first 2018 rows (begin ~99 km, peak
  between begin and end, speeds 12-74 km/s).
- NRLMSIS 2.1 via pymsis 0.13 in a project venv on D:. Point mode (equal-length arrays) confirmed;
  96 km density 1.07e-6 kg/m3, matches US Std. Atm.
- Smoke test on 2018-2020 (74,653 good meteors, 9 showers): pipeline runs, Geminids rank 2 of 9.

### Deviation 1 (after the smoke test, before the full run)

The hero plot showed the sporadic cloud crossing the iso-pressure lines: pressure at peak falls with
speed for every kind of meteoroid, not only fragile ones. The pre-registered model adjusts for mass and
angle but not speed, so its ladder partly ranks showers by speed. Added, and labelled as not
pre-registered: each shower's median residual against a sporadic baseline fitted on
spline(log v) + spline(log m) + log cos z. K1, K3 and H4 are re-run on it. The pre-registered results
are still reported first and unchanged.
