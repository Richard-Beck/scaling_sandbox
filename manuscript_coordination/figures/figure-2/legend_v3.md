# Figure 2, version 3 (draft, 11 December 2026)

Run the renderer to generate the draft locally.

**What changed from version 2.**
- **Shared parameters.** The fixed disk and the crawler now share reaction rate *K* = 400, diffusion 1/Pe = 0.32 and binding *m* = 0.5. The disk previously used *K* = 500 and 1/Pe = 0.30.
- **Crawler settings.** The crawler uses tension χ = 0.36, contractility threshold ρ* = 0.38 and a 256² grid. Version 2 used χ = 0.30 on 192², and its noiseless cells began to turn or circle within about 100 time units.
- **Sizes.** Total GTPase *C* runs from 7 to 13 in unit steps, with no screening.

**Figure 2. The protein scaling rule determines how baseline polarity changes with cell size.**

**(A)** Fixed disk of area 2, with active protein on the same color scale as before. Profiles are taken along the diameter through the pole and around the circumference. Reaction rate *K* = 400 and diffusion 1/Pe = 0.32 are the crawler's values. The disk is a 192² run, time 9, contrast 1.009. Its pole width is 2.235 at the boundary, compared with 2.252 under version 2's disk parameters. The 256² disk baseline gives the same width to within 0.01%.

**(B)** Unchanged from the approved version: the one-dimensional line model, which shares no parameters with the two-dimensional models.

**(C)** Steady, straight-crawling deformable cells at *C* = 7, 9, 11 and 13 (areas 2.74, 3.64, 4.57 and 5.50). Settings:
- χ = 0.36, *K* = 400, 1/Pe = 0.32 and ρ* = 0.38 are fixed, and area emerges from *C*.
- 256² grid, periodic square of side 5, interface width 0.16, no noise.

Each cell is shown 60 time units after it was placed on the 256² grid with its pole at 22.5° to the lattice, centred on its centroid and rotated so the pole points right. Color is active protein inside the φ = 0.5 contour. All four cells share one length scale. The right-hand plot gives active protein along the φ = 0.5 boundary, measured from the rear point (dot), darker for larger cells.

Mean concentration *C*/*A* falls from 2.56 to 2.36 (−7.4%) across a 2.0-fold range of area. The crawler therefore sits near the fixed-concentration rule, slightly below it.

**(D)** As version 2, with every series re-measured under the common parameters:
- **Disk:** 256² baselines from [`../fixed-disc-shared/data/baseline-256.jsonl`](../fixed-disc-shared/data/), triangles.
- **Crawler:** all seven sizes from *C* = 7 to 13, diamonds, each the mean over three starting pole angles (0°, 22.5° and 45° to the lattice). Every metric varies by less than 0.005 across starting angles.

Metric definitions are those of version 2:
- **Longitudinal width** is the inward cap depth from the front along the pole heading.
- **Circumferential width** integrates (boundary activity − minimum)/contrast along the boundary.
- **Polarized area** counts interior area at or above the half-contrast cutoff.
- **Normalization:** relative size is √(*A*/*A*₀) for the crawler, with *A*₀ = 2.74; widths are divided by the smallest crawler's values.

Results for a 1.42-fold increase in linear size:
- **Crawler circumferential width** rises 1.22-fold, from 5.02 to 6.11. It falls from 82% to 65% of the perimeter.
- **Crawler cap depth** falls from 0.80 to 0.67. In version 2 it was nearly constant (0.52–0.55), probably because the cells were shorter at χ = 0.30.
- **Crawler polarized area** rises from 2.31 to 2.95.
- **Disk under fixed concentration:** widths scale with size, as before (width 2.236, 3.207 and 4.572 at areas 2, 4 and 8).
- **Disk under fixed pole width:** width stays at 2.235.
- **Disk under fixed total protein:** the pole exists only up to area 2.15, so failure markers are drawn at areas 4, 6 and 8 only.

The crawler's circumferential width grows more slowly than linear size. Like version 2, it falls between the fixed-width and fixed-concentration disks. Because the two models now share their reaction parameters, the absolute values can be compared, not only the trends.

**Straight crawling at the common settings.** All 21 noiseless cells (7 sizes × 3 starting angles) were followed for 300 time units after the settle. Every one kept a single pole throughout, with the pole criterion of contrast ≥ 0.35 and one boundary patch. None circled. The table is in [`../deformable-baseline/baseline-summary.csv`](../deformable-baseline/baseline-summary.csv).

The heading still drifts slowly toward the lattice diagonal. That is the 256² remnant of the square-lattice anisotropy that pinned headings on 128².
- **Started at 45°:** cells stay within 0.1° for *C* ≤ 9. Larger cells drift 1.6–5.6° and then hold.
- **Started at 22.5°:** cells turn 0–14° toward 45° and then stop. Late rates over the last 60 units are below 0.03° per unit.
- **Started at 0°:** *C* = 7 and 8 stay exactly on the axis, which is an unstable symmetric heading. Larger cells turn 26–38° toward the diagonal over 300 units.

The drift settles and does not compound into circling. Its sign matches a fourfold lattice torque with stable headings on the diagonals.

**Data provenance.**
- **Starting states:** 192² χ = 0.36 states in the full simulation archive were resampled to 256², rotated and settled for 60 units with [`../deformable-baseline/baseline.mjs`](../deformable-baseline/baseline.mjs) (`node baseline.mjs 7,8,9,10,11,12,13 22.5,0,45`). States below *C* = 10 are continuations from larger cells; *C* ≥ 10 are seeded.
- **Rendering:** run `python render_v3.py` using the included 21-row table. The seven bundled checkpoints support a partial check with `python deformable_baselines_v3.py`.
- **Disk:** baselines come from [`../fixed-disc-shared/shared.mjs`](../fixed-disc-shared/shared.mjs) `baseline 256`; the panel A profile comes from `node disk_profile_shared.mjs`.
