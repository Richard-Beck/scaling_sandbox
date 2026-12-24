# Offline data guide

The [machine-readable manifest](data/manifest.tsv) records byte counts and SHA-256 hashes. Paths below that begin with figure names are relative to [the figures directory](manuscript_coordination/figures/).

| Inputs | Origin and use |
|---|---|
| `figure-1/data/` | Digitized observations, Xuan MSD curve, Hosny observations and summaries from the October 3 OU refit. See the [five sources](manuscript_coordination/figures/figure-1/legend.md). Old figure numbers in filenames identify the original exports. Source columns refer to historical extraction records. |
| `figure-2/`, `fixed-disc-shared/data/` | Line profiles, shared disk profile, baseline measurements, 21 crawler summaries and weak disk trials. The 450 disk observations are the unique simulation conditions at three times from 150 jobs. Repeated rows in the earlier merged table were excluded. |
| `deformable-baseline/data/` | Seven 256² restart states at initial orientation 22.5°, one per C. Each contains fields, settlement history and pole measurements. The other orientations contribute to the summary tables only. |
| `figure-3/data/`, `strong-reversal/data/` | Ring weak responses and strong cue thresholds. Filter by geometry when using historical tables. |
| `data/*-cues.json.gz` | 96 disk records and 106 crawler records. Includes trial outcomes, doses and selected crawler snapshots. A missing threshold can indicate loss of polarity or failure to reverse. Check eligibility and final pole status. |
| `data/{ring,disk,crawler}.json.gz` | 96 ring, 96 disk and 124 crawler runs. All retain times, headings in radians and contrasts. Crawler samples include centroid x and y, area, components and major patch counts. Profiles or frames are retained for example replicates. Model time and distance are dimensionless. |
| `data/sensitivity/` | Condition means for the separate 60-unit fixed-tension screen and 300-unit fixed versus scaled tension study. The latter summarizes 3,400 trajectories. Columns ending in _n and _sd give counts and standard deviations. These are separate from the common crawler ensemble. |
| `figure-5/results.csv` | Header only. The synthetic example generates a trajectory in memory. The [visual review pilot](reviews/sum159-tracking-pilot.pdf) contains selected SUM-159 IncuCyte microscopy crops from tracking checkpoint 01 with reviewer-drawn contours, object IDs and confidence grades. Full images and experimental tracks stay in managed storage. |

## Read an ensemble

```python
import gzip, json
with gzip.open("data/crawler.json.gz", "rt") as stream:
    runs = json.load(stream)
for name, run in runs.items():
    if run["C"] == 9 and run["strength"] == 0.3:
        print(name, run["replicate"], run["samples"][0]["area"])
```

The keys preserve the source filenames. Each value contains selected measurements for one run. The projection in [tools/compact.py](tools/compact.py) reads the original simulation tree. It is only needed to rebuild the five bundles from a complete campaign. It writes into data/ and should be run in a scratch checkout. It does not reconstruct fields.

## Reproduction boundaries

The renderers use frozen inputs. The OU renderer reads the selected fit summaries. To explore one optimizer start run `python manuscript_coordination/figures/figure-1/scripts/fit.py 0`. The fit writes a separate result. The full regularization and sensitivity campaign is archived.

The [ring example](examples/ring.py) starts from the model equations. The [cell example](examples/cells.mjs) initializes a disk and restarts a crawler. To measure the seven bundled states, run `python manuscript_coordination/figures/figure-2/deformable_baselines_v3.py` and inspect rebuilt.csv. Generating the full onset series from scratch requires the archived 192² states. For a new short noise run, use `node manuscript_coordination/figures/figure-4/crawler_noise_v3.mjs 9 0.3 1 2 22.5` in a scratch checkout. New simulations do not change the frozen inputs.

Reference environment for the offline checks used Python 3.15, NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2, pandas 3.1.2 and Node.js 24.24.0. The December cluster simulations used Node.js 22.17.1.
