# Flavonoids–docetaxel: revised computational release (v0.3.2 archive candidate (software v0.3.0))

Based on the supplied November 2026 Zenodo v1 archive, updated for the December reviewer revisions. Existing public repository metadata and licence must be retained when merging. This is a local release candidate, not a published release.

## Run
From the repository root, install `python -m pip install -r requirements.txt`, then run `python run_all.py --reviewer-validation`. Run `python -m pytest -q` for tests. Outputs go to `outputs/`; archived supplementary CSVs are never overwritten. Optional GEO reconstruction: `python run_all.py --with-geo` after acquiring external inputs listed in `data/external/README.md`.

## Changes
- Hill bounds B=[0,V0], C50=[0.1,1000] µM, h=[0.2,6]; interaction A=[-100,100] pp, K=[1,500] µM. Objective penalty lambda*A² with lambda=0.0225 (residual multiplier 0.15). The code uses predicted-minus-observed residuals, equivalent after squaring to the manuscript's observed-minus-predicted residuals.
- Reviewer comment 7: single-agent parameter stability, multistart and SSE profiles (S12–S15).
- Reviewer comment 8: combination LOBO with training-only calibration and training-mean benchmark (S16–S18).
- Corrected supplementary numbering: prior paired-comparison S2 is now S4; S2 is Hill IC50 biological stability. S3 has summary and biological-level companion CSV.
- Original normalized biological means and processed GEO tables retained. No raw absorbance or licensed third-party input files distributed. Biological n=3; internal validation only. SSE profiles are descriptive, not confidence intervals. Bliss deviations do not establish synergy.

## Completeness and limitations
See SUPPLEMENTARY_MANIFEST.csv. S10 and S11 have now been supplied by the author and included. Generic CTD overlap code is not a reproduction of the exact 22-gene intersection. Historical supplementary tables are preserved rather than silently replaced by regenerated values; exact concordance of every older table is not certified. Earlier audit documents describe the previous version and are retained for provenance. Optional GEO and CTD workflows are not certified by the cellular validation tests.

Repository: https://github.com/radoslawdzik-jpg/flavonoids-docetaxel
Previous archive: https://zenodo.org/records/24507296

Local checks: see `docs/RELEASE_VALIDATION.md`.

Archive v0.3.2: no pre-rendered figures are distributed. All supplementary tables S1–S18 are included, with the S3 companion CSV. Plot-generating source code is retained where applicable. Software and numerical data are unchanged from the previous archive.
