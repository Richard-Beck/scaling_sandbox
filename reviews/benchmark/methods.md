# Scoring and reproduction

[Benchmark report](README.md) · [All 52 ranks](ranking.md) · [Counts by sample](totals.csv)

## Reference and matching

Use the middle pair of each [reviewed sequence](../README.md). Only this one-frame transition carries an identity grade. Of the 128 questions, 71 have high header confidence. The 42 medium and 15 low questions are excluded. U001 and U002 have identical central annotations. The U001 row scores both sources, with the upper cell A as focal and B recorded separately. This leaves 70 transitions in 18 fields. All annotated sources contribute equally, including neighbors. Extending the focal grade to neighbors is a working assumption.

The challenge set was mined for disagreements, splits, mergers, large jumps and exits. The random set was drawn from original LNS source masks before mining. Both are conditional on review confidence. In the table, “sources” counts reviewed objects at the earlier frame, and “links” counts individual successor edges.

| Sample | Scenes | Sources | Destinations | Links | Divisions | Local ends |
|---|---:|---:|---:|---:|---:|---:|
| Challenge | 46 | 185 | 192 | 192 | 8 | 2 |
| Random | 23 | 64 | 67 | 65 | 2 | 1 |
| Disputed | 1 | 2 | 1 | 1 | 0 | 1 |
| Total | 70 | 251 | 260 | 258 | 10 | 4 |

Rasterize polygons at native pixel centers. Match each frame independently by one-to-one assignment, maximizing the number of matches with intersection over union (IoU) ≥0.50, then summed IoU. Use the full predicted mask area, including portions outside the crop. Each camera frame has its own coordinates. Motion compensation is already reflected in the reviewer’s choice of crop. No motion estimate or predicted identity enters matching.

A repeated ID indicates continuation. When the base ID disappears, new numeric suffixes identify daughters. This gives 237 continuations, nine binary divisions, one three-way division and four sources with no visible successor (C052 A, C061 A, C099 C and U002 B). A local end says nothing about later fate. New C in C021 and B in C076 contribute to detection only. Predictions use direct one-frame links from each saved fit, including all parent and daughter edges. Exclude dummy endpoints and gap hypotheses.

## Counts in the score files

- **Exact source.** A matched source must have precisely the mapped successor set. Every required destination must match and have only that parent. A local end requires no outgoing edge. The denominator `n` equals `exact + missed_src + missing_target + association`. The second failure category counts matched sources missing at least one destination mask. The last requires all masks present. An endpoint match can still be an imperfect segmentation.
- **Detection.** `found / objects` counts matched outlines in both frames. `missed_dst` counts all missing destination masks. `extras` counts unmatched predictions with at least half their pixels inside one outline. Unreviewed surroundings prevent a whole-field false-positive estimate.
- **Links.** Count each edge incident to a mapped source or a mapped required successor once. This catches outgoing jumps and additional parents outside the crop. A correct arm contributes to `tp` even if a second arm invalidates the source. Other incident links contribute to `fp`. Every missing reference arm contributes to `fn`, split into absent endpoint masks (`link_mask`) or absent edges with both endpoints matched (`link_assoc`). With complete masks, `missing_out` and `extra_out` count sources with those errors. Their intersection is `wrong_dest`. A co-parent alone also invalidates an identity.
- **Events.** `event_ok` requires a matched source with correct out-degree and no merger. It ignores destination identity. `merges` counts distinct multi-parent destinations touching a matched source or mapped required successor. `merge_src` counts reviewed sources linked to such destinations. `div_called` counts sources with multiple outgoing edges. `div_false` counts calls on non-dividing sources. `div_missed` and `div_unseen` separate failures to call a division on a matched source from undetected mothers. `div_exact / div` requires the correct daughters. `end_exact / end` scores local ends, and `end_false` counts matched nonterminal sources with no outgoing edge.
- **Sensitivity.** Retain the original assignments. `hi_found / hi_objects` uses 58 high-grade outlines. `hi_tp / hi_links` uses all 18 edges with two high endpoints. `hi_exact / hi_n` uses 14 complete high-grade decisions, so one high-grade daughter cannot turn a mixed-grade fork into a continuation. `exact30` and `exact70` independently rematch all outlines at IoU 0.30 and 0.70. `focal` scores the single focal source per scene and `all_exact` requires every source to be correct. `disputed_b` is meaningful only in the nominated row.
- **Ranking.** Sum exact counts, use shared competition ranks for ties and sort tied names alphabetically. Field omission and paired win counts are descriptive checks. Nearby objects and frames are correlated.

## Saved comparisons

The 24 graph runs combine three searches (`lns`, `kl`, `residual`), four objectives (base, `mass` per-frame area, `segment` per-segment area and `clock` cell cycle), and two merger policies (`tree_` forbids mergers). `merge10_lns` and `merge10_clock_lns` are the seed and refined histories with ten units per extra parent.

Other histories include preliminary tracks, full-field seeded tracking, dense continuity `r0`–`r4` and earlier `mixed_r0`–`mixed_r4` (four shared fields). Dense R0 is the attachment fit. R3 was an experimental branch. The remaining comparisons include latent, refinement and conservation (the last two at search seeds 42 and 1703), plus nine joint fits.

- `joint` is the baseline. `permissive` and `conservative` scale costs for nonstandard events by 0.8 and 1.2.
- `fixed_masks` suppresses partition, union, transport and cluster operations. `without_flow` removes the explicit flow cost with proposals fixed.
- `p85`, `p70`, `p55` and `p40` multiply unexplained interior endpoint prices by 0.85, 0.70, 0.55 and 0.40.

Older saved event ledgers supply selected links and mask operations. The loader replays the stored seam offsets on the original detections. It performs no optimization. Excluded experiments had only score summaries or partial traces (including cost deletions), window-only coverage, perturbed inputs or duplicate exports. These are 52 saved histories with shared inputs and often identical decisions.

## Reproduce

Run from this directory. The published [per-case file](cases.csv.xz) contains 3,640 CSV rows compressed with XZ. These two commands use only the Python standard library. The first also writes `totals.csv`.

```sh
python3 summarize.py
python3 compare.py
```

For an independent rescore, set DATA to the managed SUM-159 acquisition analysis root containing graph, continuity and masks. Set ANNOTATIONS to the combined boundaries.json for the full review at revision 99ab28c. Set CACHE to a fresh private scratch directory. The public repository excludes raw fields and fitted histories. The analysis ran with Python 3.12.14, NumPy 2.5.2, SciPy 1.18.0, Matplotlib 3.11.1, h5py 3.16.0 and pandas 3.0.5. Use a single CPU thread and keep assertions enabled.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 test_score.py
python3 receipts.py "$DATA" --rehash
python3 verify_fits.py "$DATA"
python3 extract.py "$DATA" "$ANNOTATIONS" "$CACHE"
python3 score.py "$CACHE" "$CACHE/rebuilt.csv.xz"
python3 shared.py "$CACHE"
xz -dc "$CACHE/rebuilt.csv.xz" > "$CACHE/rebuilt.csv"
xz -dc cases.csv.xz | cmp - "$CACHE/rebuilt.csv"
```

The SHA-256 manifest digest for 1,494 verified inputs was `5811a433e525a23bf76bc205423ee65da6767007208781a9a8b2b4e289923931`. The extractor also checks annotation and sample hashes. Independent readback matched 3,266 saved source assignments and 132 lineage edge sets. Joint and conservation masks matched independent exports up to label permutation in three fields. The checkpoint votes serve only as checks.
