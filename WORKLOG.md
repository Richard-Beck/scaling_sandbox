# Work log

## 2026-12-24 — SUM-159 graph refinement

[Compared two revised graph trackers](reviews/refine/README.md) after six blind re-reads. Kept the original labels. On six reserved fields basic KL rose from 50/77 to 55/77 and penalized cycle LNS from 48/77 to 51/77. The latter gain depends on one field. Both introduce premature stops. Keep revised KL for development pending independent track-end and division checks.

## 2026-12-24 — SUM-159 tracking benchmark

[Compared 52 saved fits](reviews/benchmark/README.md) on 70 high-confidence transitions. Four joint fits tied at 188/251 exact source assignments. Dense R4 scored 178, cell-cycle KL led the 24 graph fits at 160, and penalized cell-cycle LNS scored 154. The ranking changed with stricter contour criteria. Division identities remain uncertain. No new fit was run.

## 2026-12-24 — SUM-159 review collection

The [coverage index](reviews/README.md) links 128 of 128 cases, including the unchanged 12-case pilot. Each additional batch has a fresh GPT-6.3 Astra reviewer. We checked the source images, case IDs, outlines and confidence labels against checkpoint 01 and the review records. The tracking campaign was not rerun. These visual judgments await independent confirmation.

## 2026-12-24 — SUM-159 boundary review

A fresh GPT-6.3 Astra reviewer redrew the cell boundaries in [the same 12 cases](reviews/sum159-tracking-pilot.pdf). The 48 panels show 135 outlines across 46 distinct frames. C017 and C038 retain low identity confidence. The header grades the focal identity across the transition. Each object label grades its outline in that frame. U001 and U002 share the same IDs. In U002, the round object disappears from local view and its fate remains unresolved. The contours are provisional pending independent review.

## 2026-12-24 — Independent SUM-159 tracking pilot

[Review the original 12 annotated cases](https://github.com/Richard-Beck/scaling_sandbox/blob/b6fc3a677d14114aaef8b6f2308354840760ff26/reviews/sum159-tracking-pilot.pdf) across 11 scenes. A fresh GPT-6.3 Astra reviewer recorded its judgments before comparison with 24 graph fits and R4. The PDF includes the reusable annotations as a JSON attachment. Two edge cases remain uncertain. Have a second reviewer assess the difficult links before choosing a tracker for Figure 5.

## 2026-12-24 — SUM-159 tracking checkpoint and merger penalty

Compared three graph searches across 18 development fields using four objectives that shared the same image and movement costs. The alternatives added per-frame area conservation, per-segment area conservation or a cell-cycle prior. Running each combination with mergers allowed and forbidden gave 24 tracking variants per field. We preserved these fits and the R4 reference before manual review.

In a follow-up test, we charged 10 units per additional parent in the large-neighborhood cell-cycle fit. Inferred mergers fell in all 18 fields, from 16,967 to 2,155 overall. One-to-one jumps over 100 pixels rose from 20 to 208. Forbidding mergers produced 2,948 such jumps. The penalty preserved slightly more high-confidence preliminary links but matched fewer of the existing spot checks. These diagnostics leave biological accuracy unresolved.

We set aside 90 challenging transitions, 36 randomly sampled source masks and two questions about a single disputed identity. The reviewer hides predictions until requested. Next, collect independent judgments and compare errors separately for the challenge and random samples before choosing a tracking rule for Figure 5.

## 2026-12-24 — Mac setup

Aligned the Mac checkout with the AgentHub workflow and clarified the Mac’s role in modelling and preparing Figures 1–4 in the [README](README.md#work-on-mac-and-red).

## 2026-12-24 — SUM-159 experimental migration analysis

*Reporting period from 23 December 09:01 to 24 December 09:01 ET.*

### Progress

- Developed and evaluated alternative segmentation and tracking methods for the SUM-159 IncuCyte migration experiment, focusing on cell identity through contact, division, apparent attachment and detachment.
- Compared several approaches to jointly refining segmentation and lineage assignments across 18 full-field movies.
- Selected an experimental tracking refinement (R4) for further evaluation. Across 1.42 million observations, it reduced unexplained track endings from 568 to 502 relative to the initial attachment-aware fit.
- Published an interactive reviewer with automated highlighting of potentially problematic tracking events.
- Launched application of the refined method to the remaining 276 fields, bringing the intended coverage to all 294 fields.

### Interpretation

Tracking continuity has improved, although biological identity remains uncertain in difficult cases. Large apparent displacements remain particularly unresolved. Technical validation alone is insufficient to establish tracking accuracy.

### In progress

- Complete and verify plate-wide tracking.
- Characterize migration and interdivision-time distributions.
- Assess whether residual tracking errors could materially affect biological comparisons.

### Project coordination

Agreed to establish the streamlined branch as the project landing page for AgentHub, with a lightweight rolling work log. The documentation changes were pending at the close of this reporting period.

---

*Full experimental images, derived tracks and interactive reviewers remain in managed research storage.*
