# SUM-159 tracking benchmark

**Four saved joint fits tied for first at 188/251 exact source identities (74.9%).** The same objects succeeded in all four fits. They also led when each of the 18 fields was omitted in turn. The evidence favors the joint family for this panel, but cannot distinguish the four settings. The baseline joint fit trailed by just one source, cell C in [C070](../sum159-tracking-b09.pdf#page=4). The leaders continued C from frame 91 to 92. The baseline stopped C and linked a different mask to its destination.

[Full ranking of 52 saved fits](ranking.md) · [Counts by sample](totals.csv) · [Per-case scores](cases.csv.xz) · [Methods and reproduction](methods.md) · [Review index](../README.md)

## Selected results

Each source must match a reviewed outline and have exactly the reviewed successor set, including every daughter and no extra parent. A missing mask counts as a failure. The high-confidence header filter retained 46/90 challenges and 23/36 random draws. U001 and U002 ask about the same transition, counted once with two sources. All 511 central-frame outlines count, including 388 medium and 65 low contour grades.

| Rank | Saved fit | Exact | Challenge | Random | Disputed | High contours only |
|---:|---|---:|---:|---:|---:|---:|
| 1 | Joint conservative, p55, p70, p85 | 188/251 | 132/185 | 54/64 | 2/2 | 8/14 |
| 5 | Joint baseline, without flow | 187/251 | 132/185 | 53/64 | 2/2 | 8/14 |
| 14 | Seeded full field | 180/251 | 125/185 | 53/64 | 2/2 | 9/14 |
| 16 | Dense R4 | 178/251 | 123/185 | 53/64 | 2/2 | 9/14 |
| 27 | Cell-cycle KL, mergers allowed | 160/251 | 111/185 | 49/64 | 0/2 | 4/14 |
| 28 | LNS, penalty 10 before cycle refinement | 159/251 | 110/185 | 49/64 | 0/2 | 6/14 |
| 31 | Cell-cycle LNS, penalty 10 | 154/251 | 105/185 | 49/64 | 0/2 | 6/14 |
| 34 | Per-frame area KL, mergers forbidden | 152/251 | 101/185 | 51/64 | 0/2 | 3/14 |
| 38 | Cell-cycle LNS, mergers forbidden | 148/251 | 100/185 | 46/64 | 0/2 | 4/14 |
| 52 | Cell-cycle LNS, mergers allowed | 136/251 | 90/185 | 46/64 | 0/2 | 4/14 |

**Sampling matters.** Challenges deliberately enrich disagreements. Random draws started from existing LNS masks, and each draw contributes its reviewed neighbors. Neither column estimates plate-wide accuracy. On random sources alone the leaders beat R4 by one. Among the 24 graph fits, cell-cycle Kernighan–Lin (KL) led overall, while merger-free per-frame area KL led on random sources. The 10-unit penalty improved cell-cycle large-neighborhood search (LNS) over both free and forbidden mergers, but its seed stage scored higher still.

## Where the errors came from

| Fit | Masks matched | Missing source | Missing successor | Association error | Correct / extra / missed links | Exact divisions | Merger destinations |
|---|---:|---:|---:|---:|---:|---:|---:|
| Joint leaders | 419/511 | 37 | 23 | 3 | 190 / 28 / 68 | 1/10 | 0 |
| Dense R4 | 410/511 | 49 | 15 | 9 | 183 / 45 / 75 | 1/10 | 0 |
| Cell-cycle KL | 403/511 | 46 | 24 | 21 | 172 / 64 / 86 | 2/10 | 4 |
| Cell-cycle LNS, penalty 10 | 403/511 | 47 | 25 | 25 | 165 / 71 / 93 | 1/10 | 3 |
| Cell-cycle LNS, free | 406/511 | 46 | 23 | 46 | 162 / 90 / 96 | 0/10 | 10 |

The three failure columns partition the 251 source decisions after removing exact successes. Of the leaders’ 68 missed links, 62 lacked a matched endpoint and six lacked the edge despite both matches. On the 178 sources with all required masks matched by both the leaders and R4, the leaders got 177 right and R4 got 171. They beat R4 in 15 scenes, lost in eight and tied in 47. Omitting any one field left a lead of 7–12 sources.

**Division remains unreliable.** The leaders called five divisions, four at reviewed divisions, but recovered every daughter correctly just once. Original LNS, residual search and per-frame area LNS each recovered 4/10. No merger was annotated, so we can count extra mergers but cannot estimate merger recall. In [U001 and U002](../sum159-tracking-pilot.pdf#page=11), R4 and the joint leaders continued the upper cell and ended the lower cell’s local track. The penalized fit merged them. The lower cell’s subsequent fate is unknown.

## Sensitivity and reference quality

Only 14 source decisions in nine scenes had high grades on the source and every required destination. Seeded tracking and the continuity fits tied at 9/14, ahead of the joint leaders at 8/14. Considering individual high-to-high links, R4 recovered 10/18 and the leaders 8/18. Requiring mask intersection over union of 0.70 instead of 0.50 put seeded first (83/251), followed by R4 and its dense siblings (82/251), with the joint leaders at 78/251. At 0.30 the joint leaders retained first place (220/251). The preferred tracker depends on how tightly its masks must follow the reviewed boundaries.

Richard judged the high-confidence **pilot** fields entirely correct, including individual annotations with lower contour grades. This was his visual assessment of the pilot. Independent accuracy across the full collection remains unverified. No objective was tuned or refitted.
