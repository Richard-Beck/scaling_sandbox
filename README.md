# Cell size and migration persistence

Does enlargement after whole-genome doubling change how long a cell keeps moving in one direction? This project connects published migration measurements to polarity models and single-cell experiments.

## Current work

This README on the `streamlined` branch is the project landing page. See the [work log](WORKLOG.md) for recent progress and [working instructions](AGENTS.md) for contributing to this branch.

For Figure 5, we are evaluating SUM-159 tracking quality before comparing migration across groups. The [tracking benchmark](reviews/benchmark/README.md) compares 52 saved fits against the high-confidence reviews. The [review index](reviews/README.md) lists the original case IDs and links to the [12-case pilot](reviews/sum159-tracking-pilot.pdf) and the subsequent annotated image sequences. Full experimental images and tracks remain in managed research storage. The [synthetic example](examples/synthetic_track.py) lets you test trajectory measurements offline.

Start with the [five-figure results outline](RESULTS_OUTLINE.md). The [data guide](DATA_MANIFEST.md) explains what can be inferred from each dataset. The [decision record](DECISIONS.md) lists unresolved questions and archived work.

## Work on Mac and Red

The Mac work included developing the polarity models and streamlining Figures 1–4 for local use. With the [compact inputs](DATA_MANIFEST.md), you can run short simulations, render all four figures and check the Figure 4 numerical summary on a Mac. Use Red for full simulation campaigns and SUM-159 image processing. The local Figure 5 example uses synthetic tracks.

## Run locally

This branch has independent history. Clone just this branch to avoid downloading the historical campaigns.

```sh
git clone --single-branch --branch streamlined https://github.com/Richard-Beck/scaling_sandbox.git scaling-streamlined
cd scaling-streamlined
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python tools/verify.py
python tools/verify.py --figures
```

Use Python 3.11+ and Node.js 22+. The verification command checks the input hashes, tests the OU model, runs short ring, disk and crawler simulations, and exercises trajectory measurements on synthetic data. The figure option also renders Figures 1–4 and compares the full Figure 4 numerical summary to the reference. PNGs appear next to each renderer. No scheduler, raw microscopy, credentials or external data downloads are needed after installation.

For an interactive experiment, open [viewer.html](cell_motility/viewer.html) locally in a browser. The viewer starts with exploration settings. Use the [checkpoint example](examples/cells.mjs) for the shared model parameters.

## Where to work

| Figure | Scientific question | Entry point |
|---|---|---|
| [1](manuscript_coordination/figures/figure-1/legend.md) | Which persistence and noise parameters fit published data? | [OU fit](manuscript_coordination/figures/figure-1/scripts/fit.py) and [predictions](manuscript_coordination/figures/figure-1/render.py) |
| [2](manuscript_coordination/figures/figure-2/legend_v3.md) | How does pole width scale with size? | [Line and ring solver](manuscript_coordination/figures/figure-2/render.py) and [baseline comparison](manuscript_coordination/figures/figure-2/render_v3.py) |
| [3](manuscript_coordination/figures/figure-3/legend_v2.md) | When does a cue turn, replace or extinguish a pole? | [Cue analysis](manuscript_coordination/figures/figure-3/render_v2.py) and [crawler perturbations](manuscript_coordination/figures/deformable-baseline/pulses.mjs) |
| [4](manuscript_coordination/figures/figure-4/legend_v3.md) | How do heading and displacement change under noise? | [Ensemble analysis](manuscript_coordination/figures/figure-4/render_v3.py) and [reference statistics](manuscript_coordination/figures/figure-4/summary_v3.json) |
| [5](manuscript_coordination/figures/figure-5/legend.md) | Does replicated SUM-159 migration support the predictions? | [Synthetic readout example](examples/synthetic_track.py) and [empty results schema](manuscript_coordination/figures/figure-5/results.csv) |

The experimental comparison is pending. Simulation results are draft evidence. The numerical checks establish reproducibility of the supplied analyses, without validating the biological hypothesis.
