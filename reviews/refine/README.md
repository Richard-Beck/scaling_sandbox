# Refining the SUM-159 graph trackers

**Keep the revised basic graph as the lead development candidate.** On the six fields reserved before tuning, it recovered 55/77 exact source identities, up from 50. Four fields improved, one tied and one declined. The revised cell-cycle model rose from 48 to 51, but removing B2_44 erases the net gain. Both candidates end more tracks prematurely. Division recovery remains poor.

[Blind review of six cases](adjudication.md) · [Failure diagnoses](diagnostics.md) · [Configurations and replication](methods.md) · [Development trials](development.csv) · [All counts](totals.csv) · [Per-case scores](cases.csv.xz)

## Exact sources

Each source needs a matching mask and exactly the right successors with no co-parent. The primary mask threshold is 0.50 intersection over union (IoU). Missing masks count as failures. The two sets of columns below regroup the same 251 sources. The last column counts the two sources in the shared U001/U002 transition.

| Tracker | All /251 | Development /174 | Reserved /77 | Challenge /185 | Random /64 | U /2 |
|---|---:|---:|---:|---:|---:|---:|
| Older joint leader, conservative | 188 | 127 | 61 | 132 | 54 | 2 |
| Dense R4 | 178 | 124 | 54 | 123 | 53 | 2 |
| **Revised basic graph** `kl_prior` | **175** | 120 | **55** | 122 | 51 | 2 |
| **Revised cycle LNS** `lns_branch_half` | **167** | 116 | **51** | 117 | 48 | 2 |
| Unpenalized cycle KL `clock_kl` | 160 | 110 | 50 | 111 | 49 | 0 |
| Basic graph `kl` | 159 | 109 | 50 | 110 | 49 | 0 |
| Ten-unit LNS before cycle refinement | 159 | 109 | 50 | 110 | 49 | 0 |
| Penalized cycle LNS `merge10_clock_lns` | 154 | 106 | 48 | 105 | 49 | 0 |

Of 56 held-out challenge sources, basic KL rose from 34 to 38 and penalized cycle LNS from 31 to 34. Of 21 random sources, KL rose from 16 to 17 and cycle LNS stayed at 17. The paired changes were six gains and one loss for KL, five gains and two losses for cycle LNS. Across all fields the latter lost one random assignment overall.

## What changed

- **Basic graph.** Keep the Kernighan–Lin marker search. Charge two units per departure from the initial marker set, two per additional parent or daughter, and cap the registered camera entry or exit price at four units. There is no area or clock term. On development fields, anchoring alone scored 111, the three-unit endpoint cap alone 110, and both 113. The four-unit cap with branch charges scored 115. Adding marker retention brought it to 120, just one ahead of freezing the starting markers.
- **Cell-cycle graph.** Keep large-neighborhood search and ten units per additional parent. In the seed stage, charge two per additional daughter and cap endpoints at four. Refine real links at half the former clock weight. This scored 116 on development, versus 115 with the full clock. Halving the clock alone gave no gain. The uncapped fork-fee control also tied the baseline at 106. A different seed-only configuration reached 119 but fell to 109 with the standard clock.

The earlier joint leaders still lead overall. Neither candidate changes the production pipeline.

## Error tradeoffs

Mask failures combine missing sources and missing required targets. Association failures have all required masks. Those two columns plus exact sources exhaust each sample. Division columns count exact families and spurious calls separately. Mergers are distinct multi-parent destinations touching evaluated links. False ends are detected nonterminal sources without a successor.

| Tracker and sample | Mask failures | Association | Exact divisions | False divisions | Mergers | False ends |
|---|---:|---:|---:|---:|---:|---:|
| KL challenge | 56 | 19 | 1/8 | 11 | 3 | 0 |
| Revised KL challenge | 53 | 10 | 1/8 | 7 | 1 | 3 |
| KL random | 14 | 1 | 1/2 | 1 | 0 | 0 |
| Revised KL random | 13 | 0 | 1/2 | 0 | 0 | 1 |
| Cycle LNS challenge | 59 | 21 | 0/8 | 5 | 2 | 0 |
| Revised cycle LNS challenge | 57 | 11 | 1/8 | 3 | 0 | 6 |
| Cycle LNS random | 13 | 2 | 1/2 | 2 | 0 | 1 |
| Revised cycle LNS random | 14 | 2 | 0/2 | 1 | 0 | 1 |

Both candidates resolved U001/U002 by allowing B to end locally. In C107 both recovered A’s fork, but KL lost B’s fork. Neither fixed C049 B or C058 D. A missing candidate or a contour just below threshold can defeat an otherwise plausible assignment. The [blind review](adjudication.md) supported four original lineages with a timing caveat in C058. Two remained uncertain. No label was changed.

**Most gains came from association.** Across 511 outlines, KL matched 403 before and 412 after. Cycle LNS matched 403 before and 402 after. Across the 18 movies, KL track ends before the last frame rose from 13,115 to 23,387. Cycle LNS ends rose from 16,237 to 26,248. The four-unit endpoint cap makes dropping an extra parent cheaper than paying ten in the seed stage. The clock freezes these terminals. Observed merger destinations across those movies fell from 2,155 to zero in revised cycle LNS. This behavior can fragment real trajectories.

**Evidence limits.** The reserved fields are from the same six wells and were included in the earlier benchmark and clock calibration. The sample favors difficult transitions, includes correlated neighbors and has only one reserved division. At stricter mask IoU 0.70, reserved KL falls from 24 to 23 exact and cycle LNS rises from 24 to 25. Test on prospectively sampled movies with independent outlines and explicit track-end review before drawing biological conclusions.
