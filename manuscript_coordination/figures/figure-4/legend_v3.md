# Figure 4, version 3 (draft, 11 December 2026)

Run the renderer to generate the draft locally.

**What changed from version 2.**
- **Crawler settings:** tension χ = 0.36 (was 0.30) on a 256² grid (was 128²).
- **Crawler sizes:** *C* = 7, 9, 11 and 13 (areas 2.74, 3.64, 4.57, 5.50), taken from the Figure 2 version 3 series.
- **Disk:** shares *K* = 400 and 1/Pe = 0.32 with the crawler.
- **Main consequence:** version 2's weak-noise circling has gone. On 128² at χ = 0.30, weak noise set the crawlers circling, and larger cells circled more. On 192² they circled even without noise (version 2 Grid caveat). At the common settings, all noiseless cells stay straight for 300 units (Figure 2 version 3), and weak-noise crawlers stay persistent.

**Figure 4. Noise, size and persistence across the ring, fixed disk and deformable crawler.** All quantities are in model units. Ring and disk follow fixed-concentration scaling, with lighter shades for smaller cells. Crawler sizes use the Figure 2 version 3 colours, light to dark with increasing area.

**(A)** The noiseless straight crawler.
- **Parameters:** χ = 0.36, *K* = 400, 1/Pe = 0.32 and ρ* = 0.38 are fixed, and area emerges from total GTPase *C*.
- **Left:** the *C* = 9 cell at onset, 60 units after it was placed on 256² with its pole at 22.5° to the lattice.
- **Right:** area, centroid speed and *C*/*A* for all seven sizes, averaged over the three starting pole angles of Figure 2 version 3. Filled diamonds mark the four sizes used below. All seven sizes crawl straight with a single pole (shaded).
- **Trends:** speed rises from 0.22 to 0.39 across the four sizes, and *C*/*A* falls by 7%.

**(B)** Kymographs of boundary active concentration under moderate and strong noise, for a smaller and a larger cell of each model. Angles are relative to the initial heading.
- **Ring:** version 1.
- **Disk:** areas 2 and 4 at the shared parameters.
- **Crawler:** areas 2.74 and 5.50, with angles measured from the moving centroid.

**(C)** Heading autocorrelation under moderate noise. A pair counts only if both samples have a measurable pole (contrast ≥ 0.35). Shading: 95% interval.
- **Ring:** version 1, n = 16 per size.
- **Disk:** shared parameters, n = 16 per size. Lag-2 correlation is 0.956 and 0.981 for areas 2 and 4, and lag-10 correlation 0.80 and 0.90. The archived disk gave 0.84 and 0.92 at lag 10, so the shared parameters barely change the disk.
- **Crawler:** n = 10 per size. Heading decorrelates within about 10 time units, much faster than the ring or disk. Lag-2 correlation is 0.50, 0.82, 0.86 and 0.87 in order of increasing area. The smallest cell is markedly less persistent than in version 2 (0.70); the others match version 2 (0.79–0.86).

**(D)** Polarity and migration.
- **Left:** polarity heading and migration direction (centroid displacement over 1 time unit) for the area-2.74 crawler under moderate noise, first 60 units.
- **Right:** mean cosine of the angle between them (95% bootstrap intervals).
- **Results:** migration follows the pole under weak noise (≥ 0.997) and moderate noise (0.96–0.99). Under strong noise, alignment falls to 0.72, 0.79, 0.81 and 0.84, rising with size.

**(E)** Persistence and displacement.
- **Top right:** paths of replicate 0 at weak and moderate noise over the first 60 units, rotated so the onset heading points right (dot). The bar is 5 length units.
- **Bottom left:** heading autocorrelation under weak noise to lag 60.
  - Lag-20 correlation is 0.92, 0.83, 0.68 and 0.74 in order of increasing area.
  - The minimum over lags to 60 is 0.62, 0.68, 0.02 and 0.19 (version 2: −0.20 to −0.78, from circling).
  - Mean absolute rotation is 0.4, 1.0, 1.9 and 1.7° per time unit (version 2: 3.4–7.2).
  - Larger cells wander more than smaller ones under weak noise, but none circles. The two largest cells have wide intervals (minimum −0.27 to +0.59 across seeds).
- **Bottom centre:** correlation of migration direction at lag 2.
  - Weak noise: 0.99 at all sizes.
  - Moderate: 0.48, 0.81, 0.83 and 0.84.
  - Strong: 0.02, 0.07, 0.12 and 0.15.
- **Bottom right:** mean squared displacement at lag 60 (log scale), with the noiseless continuation dashed.
  - No noise: 173, 364, 468 and 535.
  - Weak: 154, 307, 311 and 389.
  - Moderate: 19, 73, 90 and 89.
  - Strong: 3.6, 5.7, 7.4 and 9.3.
  - Displacement now rises with size at every noise level. In version 2 the weak-noise MSD fell with size, because larger cells circled.

**(F)** Mechanisms in the crawler, with version 1 definitions.
- **Definitions:** pole wandering is the median heading speed between consecutive single-pole samples. Competing poles is the fraction of samples with two or more major boundary patches. Replacements are heading turns of at least 90° within 2 time units while two poles coexist, per 100 time units.
- **Weak noise:** no competing poles or replacements.
- **Moderate noise:**
  - Wandering falls from 21.6 to 12.0° per time unit.
  - Replacements fall from 18.2 to 1.8 per 100 time units.
  - Competing-pole occupancy stays at 0.12–0.16.
  - The smallest cell has no measurable pole in 11% of moderate-noise samples, against 1–4% for the others. Moderate noise intermittently knocks it toward the stationary unpolarized state that coexists with crawling at small *C* (see Figure 3 version 2, panel D).
- **Strong noise:** competing poles occupy 49% of samples at area 2.74 and 85% at 5.50. Replacements stay at 42–45 per 100 time units.

These trends match version 1's turning cell and version 2's crawler. The moderate-noise contrast between the smallest cell and the rest is sharper here, because the smallest common-baseline cell (area 2.74) is smaller than version 2's (3.03).

**Noise and runs.**
- **Noise:** every 0.1 time units, a 12 × 12 lattice field with RMS strength 0.09, 0.30 or 0.60 is added to active protein, with mass exchanged with the cytosolic pool (disk and crawler). The ring uses version 1's 1D analogue at 0.035, 0.057 and 0.12.
- **Crawler runs:**
  - Each run restores the 256² onset state (*C* = 7–13, started at 22.5°; onset headings 26°, 32°, 39° and 45° for the four sizes), switches on noise and is followed for 120 time units, sampled every 0.1.
  - Seeds are those of version 1, and one deterministic continuation per size gives the noiseless reference.
  - All 124 runs completed: 116 as single-core Slurm tasks on the Red cluster, 8 locally, from the same code.
  - Under moderate noise the cell fragmented in at most 1.2% of samples, almost entirely at the two largest sizes (0.7% and 1.2%).
- **Disk runs:** the archived frozen-disk protocol (128², rotation 0.23, burn-in 6, 40 time units, 16 seeds), re-run with *K* = 400 and 1/Pe = 0.32 by [`../fixed-disc-shared/noise.mjs`](../fixed-disc-shared/noise.mjs).

**Lattice caveat.** On 256² the noiseless heading drifts slowly toward the lattice diagonal (Figure 2 version 3). The two largest cells start on the diagonal. The two smaller cells start 13–19° from it, where the noiseless drift over 120 units is 6–10°, which is small next to the noisy heading changes.

**Data provenance.**
- **Onset states:** `../deformable-baseline/data/onset-C{C}-th22.5.json.gz`.
- **Noisy runs:** `sims_v3/crawler-v3-{C}-th22.5-{strength}-{replicate}.json.gz`.
- **Disk runs:** `../fixed-disc-shared/noise/`.
- **Rerun:** from this folder, `node crawler_noise_v3.mjs 7,9,11,13 0,0.09,0.3,0.6 10 120`; on Slurm, use one task per run with `ONLY=<run id>`. The offline renderer uses the distributed compact ensembles. Rebuild these with `tools/compact.py` only from a complete campaign.
