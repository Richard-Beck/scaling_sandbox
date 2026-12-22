# Figure 3, version 2 (draft, 11 December 2026)

Run the renderer to generate the draft locally.

**Settings.**
- **Shared parameters:** the fixed disk and the crawler share reaction rate *K* = 400, diffusion 1/Pe = 0.32 and binding *m* = 0.5.
- **Crawler:** tension χ = 0.36, contractility threshold ρ* = 0.38, *C* = 7–13, 256² grid. These are the Figure 2 version 3 cells.
- **Ring:** its own one-dimensional parameters, taken unchanged from version 1 (weak cues) and from [`../strong-reversal`](../strong-reversal/) (strong cues).

**Figure 3. Weak cues translate the pole; strong opposing cues replace it.** All quantities are in model units. Colours give the scaling rules of Figure 2, and diamonds the deformable crawler.

**(A)** Ring weak-cue gain: arc displacement toward the cue per unit dose. Each point is the least-squares slope of the version 1 dose–response data, in which the cue sits at the half-height flank. Gain falls slightly with circumference: from 0.60 to 0.51 between circumferences 20 and 35 at fixed concentration, and from 0.58 to 0.55 at fixed pole width. The fixed-total-protein ring has no pole at circumference 35.

**(B)** Weak-cue gain of the fixed disk (triangles, 256²) and the crawler (diamonds, 256²), read 3 units after a flank cue of peak 0.01. Gain is radius × heading change / dose, with radius √(*A*/π).
- **Disk:** mean over five disk orientations, with the range shaded. Gain falls from 0.64 at area 2 to 0.35 at area 8 under fixed concentration, and to 0.42 under fixed pole width. Under fixed total protein the disk keeps a pole only up to area 2.15.
- **Crawler:** mean over seven lattice angles (0–45° in steps of 7.5°, each the mean of both flanks), with the range shaded.
  - Gain falls from 1.09 at area 2.74 to 0.75 at area 5.50. At matched area it is about twice the disk's (1.9–2.1 times).
  - Peak 0.02 gives the same gains (within 0.015), so the response is linear.
  - The spread across lattice angles (0.08–0.33) is orientation scatter, not a smooth function of angle. A single-angle series can therefore look non-monotonic.

**(C)** Readout time. Crawler gains at 1, 3 and 6 units after the cue (diamonds), with the fixed-concentration disk (triangles).
- **Disk:** its gain hardly changes between readouts.
- **Crawler at 1 and 3 units:** gain falls with size (0.88 → 0.61 at 1 unit; 1.09 → 0.75 at 3 units).
- **Crawler at 6 units:** gain rises with size (1.19 → 1.38). Larger crawlers respond more slowly but keep turning for longer.
- **Interpretation:** the size dependence of the crawler's weak-cue response therefore depends on when it is read.

**(D)** Crawler snapshots under the strong opposing cue with relative width.
- **Rows:**
  - Top two: the smallest and largest crawlers that reverse (areas 4.11 and 5.50), each at its shortest reversing duration.
  - Bottom: the largest crawler the cue depolarizes (area 3.64), after the longest cue tested (12 units).
- **Display:** each frame follows the centroid and keeps the original heading pointing right. The arrow marks the cue.
- **Area 4.11:** turns smoothly.
- **Area 5.50:** stretches into two lobes joined by a tether while the new front forms. The old front retracts within about 6 units after withdrawal. This elongation reaches 4.3 of the 5-unit periodic box in the run started at 0°, without wrapping.
- **Area 3.64:** the initial deposit switches the crawler into a round, stationary, unpolarized state that persists after the cue ends.

**(E)** Shortest reversing cue duration under a fixed physical cue width (top; Gaussian σ = 0.287, the area-2 disk value) and a fixed relative width (bottom; σ = 0.36 × radius).
- **Reversal criterion** (all models): single pole, at least 120° from the initial heading and within 60° of the cue 5.5 and 6 units after withdrawal. Moving crawlers must also travel toward the cue faster than 0.04.
- **Ring:** strengthened cue of [`../strong-reversal`](../strong-reversal/).
- **Disk:** 128², shared parameters. Duration limit 12 (relative) or 20 (physical).
- **Crawler, one-sided cue** (diamonds): 256², limit 12, one marker per starting pole angle (0°, 22.5° and 45°), offset slightly in area. The solid line joins the mean threshold at sizes where every starting angle reversed.
- **Crawler, push-pull cue** (green squares, dotted line): the same activator plus a front inhibitor (relative width 0.42 × radius, peak 1, rate 4), started at 22.5°, limit 20.
- **Markers:**
  - Open triangles/diamonds with arrows: not reversed by the limit.
  - Crosses: no baseline pole.
  - Purple markers on the "depol." row: the cue left the crawler in a stationary, unpolarized state (circles, one-sided cue; squares, push-pull).
- **Physical cue width:** larger cells need longer cues in every model.
  - Ring at fixed concentration: 1 → 7.5.
  - Disk at fixed concentration: 1.5 → 6.75 at areas 2.5–5.5, and no reversal by 20 at area ≥ 6.
  - Crawler: 5–5.25 at area 4.11, 10 at 4.57, and no reversal by 12 at 5.03 and 5.50. The pole survives in the last two; it just does not reverse.
- **Relative cue width:**
  - The ring's fixed-concentration threshold still rises (1.25 → 5.25).
  - The fixed-concentration disk rises from 3.75 to 5 and then drops abruptly to 1.75 between areas 4.5 and 5. With the archived disk parameters (*K* = 500, 1/Pe = 0.30) the drop fell between areas 3 and 3.5.
  - The fixed-width disk reverses from the initial deposit alone at area ≥ 6.
  - The crawler threshold is nearly size-independent and falls slightly: 3.5–3.75, 3.5–3.75, 3.25 and 3 at areas 4.11, 4.57, 5.03 and 5.50. The three starting angles agree to within one 0.25 step.
- **Small crawlers** (areas 2.74–3.64) are not reversed by either one-sided cue: the initial deposit alone (duration 0) depolarizes them. The one exception is the area-3.64 crawler started at 22.5°, which reverses under the physical cue at 4.5; from 0° and 45° it depolarizes. Removing the deposit does not help. The same cues without it depolarize these cells once the delivered dose reaches about 0.7–4. A gentler cue (deposit 0.5, rate 2) reverses the area-3.18 and 3.64 crawlers at 8 units, but still depolarizes the area-2.74 crawler at dose 0.5. These variants are not plotted.
- **Push-pull cue:**
  - With the relative-width activator, it reverses the area-2.74, 3.18 and 3.64 crawlers from the deposit alone, and the larger crawlers at 1.5 units. The large cells pass through a brief unpolarized interval before the new front forms.
  - With the physical-width activator, it reverses the area-2.74 and 3.18 crawlers at 0 and the area-3.64 crawler at 5. The four larger crawlers are depolarized at once: the inhibitor removes the front faster than the narrow activator builds a new one, and the cells spread (area 4.11 → 5.0 and 5.50 → 7.0) until the sweep stops.
  - **The stationary unpolarized state is therefore reachable at every size.** Small crawlers fall into it under one-sided activation; large crawlers fall into it when the front is removed without a wide enough rear cue.
- **Sustained:** every crawler reversal shown persisted to 24 units after withdrawal, except push-pull at area 5.50. That cell kept its pole, but its heading turned steadily away from the cue (about 2–3° per unit) and passed 60° near the end of the 24-unit follow-up.

**Grid checks.**
- **Disk:** 192² repeats of the strong sweep at areas 2, 3, 3.5, 4, 6 and 8 agree with 128² to within one 0.25 step, including the relative-cue drop and every failure to the limit.
- **Crawler:** the weak and strong runs use the 256² grid chosen in Figure 2 version 3.

**Data provenance.**
- **Disk:** [`../fixed-disc-shared`](../fixed-disc-shared/) (`discs.mjs`, `shared.mjs weak 256`).
- **Crawler:** [`../deformable-baseline`](../deformable-baseline/) (`pulses.mjs`; lattice-angle weak runs with `LATTICE=0,7.5,15,22.5,30,37.5,45`).
- **Ring:** `data/weak_dose_response.csv` and `../strong-reversal/data/cue-width-comparison.csv`.
- **Rendering:** run `python render_v2.py`.
- **Compute:** strong sweeps, weak lattice runs and the disk weak sweep ran as single-core Slurm tasks on the Red cluster (see the deformable-baseline README).
