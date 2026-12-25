# What prevented the original assignments?

These [diagnostics](diagnose.py) use the original reviewed outlines in six development cases. They explain the saved decisions independently of any later adjudication. Each mask probe asks whether one outline could match. An edit may change other objects, so its cost does not establish the feasibility or score of a complete corrected history.

## Which methods ran

The saved `kl` baseline is the unrestricted, original-objective Kernighan–Lin search in `graph/kl`. It starts from Cellpose center sites. Additional sites include strong deep interior pixels and registered centers from the two frames on either side, with nearby alternatives suppressed. The preparation step contracts the four-neighbor Kruskal watershed with every proposal and the permanent background marked. A new active subset can regroup whole contracted regions, called atoms, but cannot divide one.

For each foreground pixel with evidence *p*, the score adds (1 − 2*p*)/100. For each neighboring pair across different positive labels with contact evidence *q*, it adds (0.30 − *q*)/10. Each selected arm costs the registered distance between seed sites in pixels divided by eight. An open end costs the distance to the adjacent camera exterior on the same scale. Recording limits are free. Every seed needs an incoming and outgoing edge. KL has no cycle term, area term or separate event price. It locks successive marker flips and keeps the best improving prefix over blocks of at most three sites per frame and five frames. A full minimum-cost edge cover runs initially and after each of three sweeps, forward, backward and forward.

The penalized fit starts at `graph/merge/seed/lns`. It adds ten per parent beyond the first at a real destination and enumerates marker subsets inside blocks of up to four sites per frame and three frames, using dynamic programming across frames. The same three sweeps and edge-cover updates apply. The second stage, `graph/merge/clock/lns`, keeps that merger price, freezes masks and terminals and revises real links over three sweeps with four nearby alternatives per side. The unpenalized `clock_kl` starts from `kl` and uses the corresponding clock refinement in `graph/cycle/clock/kl`.

The clock charges negative log survival to each chain's last observation and, for a fork, negative log conditional probability of division in the next measured interval. The charge applies once per fork regardless of daughter count. Daughters start with four exponential stages remaining at rate 0.220547185 per hour. For entries, first observations at recording start and merger outputs, the weights for four through one stages are proportional to 2 raised to 0, −¼, −½ and −¾. The saved calibration used counts from all 18 fields before this split.

All 12 development fields have identical source digests within each stage. The two penalized stages match the source members in `graph/merge/merge_sources.zip`, and the unpenalized clock refinement matches `graph/checkpoint/tracking_v1.zip`. Both use the saved count rates. The original KL search predates the checkpoint source snapshot. Its receipts identify `search.cpp`, `cover.hpp` and `fit.py` by the full SHA-256 values in `ORIGINAL` in the script. The later snapshot differs for all three. The baseline uses the saved histories. Source identity and agreement in replay are separate checks.

## What the masks allow

For each outline, relax the watershed to any union of non-background atoms. Sort the atoms by fraction inside the outline and test every prefix. This gives an upper bound on IoU because adding an atom improves IoU exactly when its inside-to-outside ratio exceeds the current IoU. An optimal union can therefore be taken as a prefix. A bound below 0.50 rules out the outline even before imposing connectivity, ownership or one-to-one matching.

For a missed outline with bound at least 0.50, toggle one or two sites among the overlapping atoms and their current owners. Reconstruct the watershed. Reoptimize both adjacent frame pairs over the whole field with all other markers fixed. The table gives the lowest change in seed-stage cost among tested edits producing a mask with IoU at least 0.50. A negative change proves the search missed a feasible improvement. A positive change indicates a tradeoff within these edits. It cannot certify global optimality. Each entry is a separate edit from the saved solution.

| Original outline | Saved IoU, KL / penalized LNS | KL change | Penalized LNS change |
|---|---:|---:|---:|
| C034 A destination | .299 / .299 | +0.995 | +1.992 |
| C049 A destination | .441 / .447 | +0.194 | −3.269 |
| C049 B destination | .254 / .323 | Bound .456 | Bound .456 |
| C058 D source | .498 / .498 | +3.232 | +2.657 |
| C058 D2 destination | .478 / .478 | +3.076 | +3.056 |
| C092 B1 destination | .462 / .462 | No tested match | No tested match |
| C092 B2 destination | .230 / .230 | Bound .407 | Bound .407 |
| C107 B1 destination | .648 / .032 | Already matched | +2.356 |
| C113 F source | .387 / .387 | +4.467 | +5.738 |
| C113 F destination | .433 / .433 | +1.224 | −5.711 |

C092 B2 has no candidate center inside. C049 B has one. The atom bounds show why a change in seed cost or search alone cannot match either. In C049, KL partitions the two destinations incorrectly while penalized LNS joins both parents to a common mask. C058 D reaches 259/520, narrowly below the cutoff. In C113, fixing the destination alone can improve the penalized objective even though the source remains split.

## Link counterfactuals

With seed sets fixed, force one source's exact arms without co-parents or force an exterior edge. Remove those endpoints and solve the remaining edge cover by maximum savings matching. For the clock comparisons, restore the connected component of seed-stage links touching the indicated source in the union of the two transition graphs. Keep all other final links, then recompute travel, merger charges and lifetimes over the whole movie.

- **C034 A.** Forcing a local end costs +1.357 under KL. The penalized seed fit ends A. Forcing continuation to the mask with greatest overlap costs +1.976 there. Both clock fits inherit their respective terminal choices. The destination still misses the outline under either association.
- **C107 A.** Forcing both daughters costs +4.143 under KL with all other links free to rematch. KL gives A2 to another source. Penalized LNS initially assigns A both daughters, B to B2 and C to C. Its clock moves A1 to B and B2 to C. Restoring the earlier component saves 5.698 travel units but adds 11.109 cycle units with unchanged merger cost. The resulting +5.411 supports a clock preference for the reassignment. B1 still lacks a matching mask.
- **C092 B.** Both seed fits give B two arms. Penalized clock keeps them. Unpenalized clock moves an arm to A. Restoring the KL component saves 1.149 travel units and adds 6.062 cycle units, a net +4.913. Neither daughter matches the original outline in any of these fits.

## Reproduce

From this directory, use the [benchmark environment and original inputs](../benchmark/methods.md). The diagnostics check the saved seed-stage edge-cover costs for 36 frame pairs counting both methods and recompute four full-field clock scores to within 0.000001. The small tests independently enumerate real-edge subsets and atom unions.

```sh
python3 check_diagnostics.py
python3 diagnose.py ../benchmark "$DATA" "$ANNOTATIONS"
```
