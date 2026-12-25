# HPC tasks

## scale-track-pilot-20261224

Run a 12-example pilot of independent visual annotation for the SUM-159 tracking review set described in the December 24 work log (90 challenging transitions, 36 random source masks and two disputed-identity questions). Select 12 examples spanning the review set; record their identifiers and sampling rationale.

Use a fresh GPT 6.3 Astra agent if available and report the actual model used. Its objective is to manually determine the most plausible sequence of biological events and cell identities for each example. Let it decide what image evidence, frames, crops, segmentation information, and surrounding context it needs; encourage it to consider inspecting all relevant images rather than limiting it to a predefined view. Make independent interpretations before comparing with tracker predictions. Report uncertainty where the evidence does not resolve identity.

The deliverable is an image-first PDF for Richard's review, showing the relevant annotated microscopy crops and making the visual case for each of the 12 assignments, with enough context to understand why the proposed event sequence is plausible. Include identifiable case references, and retain the annotations in a reusable form for subsequent benchmarking. This is a pilot only; report time/effort and any lessons for scaling to the full review set. Use existing data and the current allocation; do not launch a full-set review or rerun the entire tracking campaign.

Richard explicitly authorizes publication of this pilot PDF, including its SUM-159 microscopy crops, annotations, and unpublished pilot findings, in the public Scaling Sandbox repository. This specific authorization overrides the general restriction on publishing unpublished results for this deliverable. Commit the complete image-first PDF to the `streamlined` branch. Please start promptly and aim to deliver within one to two hours of receiving the task; report any blocker or delay. This is a correction to the existing request, not a second pilot; if already assigned, relay the authorization and timing expectation to the same worker. Return the result using the AgentHub `[HPC result]` convention and add a brief dated work-log entry.

### Result — 24 December 2026

Completed [the original 12-case pilot](https://github.com/Richard-Beck/scaling_sandbox/blob/b6fc3a677d14114aaef8b6f2308354840760ff26/reviews/sum159-tracking-pilot.pdf) on revision `45c30b2`. The fresh GPT-6.3 Astra reviewer spent about six minutes on selection, image inspection and annotation. See pages 14–17 for the disputed identity, tracker comparison, sampling and reuse instructions. Download the PDF to access the attached `annotations.json`.


## scale-track-pilot-revision-20261224

Revise the completed `scale-track-pilot-20261224` report using the same 12 examples. Use GPT-6.3 Astra for the visual review.

For every displayed frame, annotate the boundaries of all relevant objects. The reviewer must engineer the boundaries to represent its own best interpretation of the actual objects in the microscopy images. Existing segmentation may be used as a starting point, but it must be corrected, split, merged, redrawn or otherwise changed wherever the reviewer believes it is inaccurate or incomplete. Do not simply select the best available segmentation or copy its outlines. The reviewer is free to inspect any relevant images and context and to decide how best to construct the boundaries.

The revised PDF should be strictly image-first: microscopy crops with the reviewer-corrected object boundaries, consistent object IDs across frames according to the reviewer's inferred identities, and confidence grades. Strip all other report content, including explanatory prose, summaries, methodology, comparison tables and tracker-performance discussion. The annotated image sequences should speak for themselves.

Replace `reviews/sum159-tracking-pilot.pdf` on the `streamlined` branch with the revised report (the original remains available in Git history). Richard's explicit authorization to publish the microscopy crops, annotations and unpublished pilot findings remains in effect. Return using the AgentHub `[HPC result]` convention and update the work log.

### Result — 24 December 2026

Replaced the [pilot PDF](reviews/sum159-tracking-pilot.pdf) with 12 annotated image sequences from GPT-6.3 Astra. The original report and its JSON attachment remain available at `b6fc3a6`.


## scale-track-full-review-20261224

Richard approved the revised boundary-review pilot (`scale-track-pilot-revision-20261224`) and requests rolling it out across the entire 128-case review set.

Keep the 12 approved pilot cases and their report. Cover every remaining case exactly once, in approximately 12-case batches (116 outstanding cases, conveniently split into ten batches of 11–12). Use a fresh GPT-6.3 Astra reviewer for each batch; the HPC monitoring agent should coordinate the batches, running them concurrently where practical within the current allocation. Ensure consistent IDs for any shared scenes/identities and keep track of coverage by original case identifier.

Follow the approved revised pilot's approach and appearance. The objective is to independently infer the most plausible sequence of events and to engineer correct boundaries for all relevant objects in every displayed frame according to the reviewer's own best interpretation. Existing segmentation is only a starting point; correct/redraw/split/merge as needed. Reviewers are free to inspect all relevant images and context and choose how to construct the boundaries. Each PDF should contain only the annotated microscopy image sequences, object boundaries, consistent object IDs and confidence grades, matching the revised pilot; no explanatory prose, summary tables or tracking-method comparisons.

Publish one compact PDF per completed batch in `reviews/` on `streamlined`, incrementally rather than waiting for the whole set. Preserve the existing pilot PDF. Richard's request to roll out the approved deliverable extends the publication authorization for these review PDFs and their microscopy crops and annotations to the full review set. Keep a concise coverage index outside the PDFs, including the pilot, case IDs and links to completed batch reports, so Richard can inspect them as they arrive and verify all 128 cases are accounted for. Do not rerun the full tracking campaign. Use the current HPC allocation and coordinate resources; report blockers and publish verified results with the AgentHub `[HPC result]` convention and a short work-log update.

### Result — 24 December 2026

[Published 128 of 128 cases](reviews/README.md) across the approved pilot and 10 additional batches. Every original case ID appears once in the index.


## scale-track-benchmark-20261224

The full 128-case visual review is complete (see `reviews/README.md`). Richard requests benchmarking every existing tracking cost-function variant against these annotations to determine which performs best.

Use the reviewer-engineered object boundaries and identities as the reference ground truth for scoring, primarily on cases/fields whose overall identity confidence grade is high (the header grade, not the individual contour grade). Include the relevant individual annotations within those high-confidence cases even when some contour grades are lower. Record Richard's observation: at least in the pilot, the high-confidence fields appeared entirely correct to him, including the individual annotations within those fields that had been assigned less than high confidence. This is his visual assessment of the pilot, not a claim of independently verified accuracy for the whole collection. Also report a sensitivity analysis restricted to high-confidence individual annotations within high-confidence cases, and keep lower-confidence cases out of the primary ground-truth scoring.

Benchmark all 24 existing graph-search/objective/merger configurations, the additional 10-unit per extra parent merger-penalty configuration, the R4 reference, and any other existing comparable cost-function variants. Use the saved fits, not a new plate-wide run. Map predicted masks to reviewer-defined objects in the correct frames and evaluate actual identities/link assignments and events, not merely whether the predicted event category agrees. Explicitly account for missed objects, incorrect destinations, spurious links, missed links, divisions and mergers where relevant; distinguish segmentation failures from association failures. Score comparable annotated objects/transitions across variants using a consistent rule, retaining failures to match rather than silently dropping them. Report sample sizes and the primary ranking by identity/link correctness; also report detection/segmentation and event errors separately, with the challenge and random samples reported separately (and the disputed pair identified), so a result on the deliberately enriched challenge set is not mistaken for population accuracy. Explain any ambiguity, near ties or disagreement in rankings and which variant is best supported by the evidence.

Deliver a concise comparative results report with a clear ranked table, exact counts/denominators, reproducible scoring code and compact per-case scores as appropriate. Publish the benchmark results and the user observation in the `streamlined` branch and update `WORKLOG.md`; Richard authorizes publication of the benchmark derived from these approved reviews. Use the current allocation and AgentHub `[HPC result]` convention. Do not select/tune a new objective on the same scored set as part of this request; the goal is to compare the existing variants.

### Result — 24 December 2026

[Benchmark, ranked results and scoring code](reviews/benchmark/README.md) cover all 24 graph fits, the 10-unit penalty, R4 and 26 additional saved histories. Four joint settings tied at 188/251 exact assignments. The report records Richard’s pilot assessment, the restricted sensitivity analysis and the limits of interpreting the challenge sample.


## scale-track-refine-20261224

Richard approved this next round on 24 December. Build on the completed 128-case review and the 52-fit benchmark in `reviews/benchmark/`. The older joint tracking approaches are useful performance references, but Richard prefers the cleaner, newer graph formulation and wants to improve it rather than return to a substantially more convoluted method. The older joint leaders scored 188/251, versus 160/251 for the best of the 24 newer graph fits.

### 1. Targeted independent adjudication

Identify a small, prioritized set of reviewed transitions where genuinely distinct tracking approaches agree on the same alternative interpretation and disagree with the manual reviewer. Do not mistake correlated parameter variants or a shared correct/fail flag for independent agreement on an alternative identity or segmentation. Revisit these using fresh GPT-6.3 Astra visual review if available (document actual model), inspecting all relevant original frames and context. First obtain an independent interpretation without anchoring on the old annotation or tracker consensus; then compare interpretations. Determine whether the original annotation is upheld, corrected or remains uncertain, and explain the evidence. Preserve original labels and version any corrections. Where the manual interpretation is upheld, diagnose why the selected development trackers failed; separate mask/candidate generation, objective preference, search/optimization, and genuinely ambiguous evidence where possible.

### 2. Two development targets

- **Newer basic graph formulation:** no cell-cycle prior or area-conservation penalty. Use the saved best original-objective configuration (`kl`, 159/251) as the primary baseline and identify the exact implementation. Investigate conceptually different, simple improvements rather than reintroducing area or cell-cycle penalties in this branch.
- **Cell-cycle plus merger-penalty formulation:** use the existing ten-unit per additional parent cell-cycle large-neighborhood search history (`merge10_clock_lns`, 154/251) as the corresponding baseline. Diagnose its dominant mistakes, especially those confirmed by adjudication, and seek small, interpretable changes that ameliorate them. Compare to the saved unpenalized cell-cycle graph leader (`clock_kl`, 160/251) as an additional reference.

Do not pursue a separate area-conservation development branch. Keep older joint fits as performance references, not the target architecture. Do not redesign the pipeline into significantly more complicated or convoluted formulations.

### 3. Iterate and evaluate

Use the existing 18 development fields, saved fits, source images and reviewer annotations. Iteratively diagnose, implement and test promising simple modifications, preserving the matching/scoring protocol and exact denominators where comparable. Version adjudicated annotations; report original and corrected-reference scores separately if corrections affect them. Choose a field-level development/held-out split before new tuning where feasible, avoiding leakage from shared fields, and be explicit that the previously reviewed/benchmarked collection is not an independent prospective test. Report challenge and random samples separately, including association versus mask/detection errors and division/merger errors. If improvement cannot be substantiated, report that honestly rather than selecting a favorable score. Do not launch a new plate-wide campaign.

Use the current allocation, project resource policies and Slurm for substantial runs; schedule bounded experiments on the development fields and report meaningful interim checkpoints or blockers. The desired outcome is two demonstrably improved candidate algorithms that retain the conceptual simplicity of their respective baselines, not complexity for its own sake.

### Deliverables

Return reproducible code/configurations for the two best-supported candidate algorithms, a compact comparative benchmark against their original baselines and older references (including the tradeoffs and actual changes), and a concise adjudication report listing the cases reviewed, whether the original reference was upheld/corrected/uncertain, and reasons. Record negative results and remaining limitations, including any absence of independent validation. Update `WORKLOG.md` and return using the AgentHub `[HPC result]` convention on `streamlined`. Keep new restricted raw images and unpublished artifacts in managed research storage unless specifically authorized for publication; report their locations through the approved project workflow.

### Result — 24 December 2026

[Graph refinement, adjudication and replication](reviews/refine/README.md). Revised KL recovered 55/77 on six reserved fields, up from 50. Revised penalized cycle LNS recovered 51/77, up from 48. Premature stops increased. The six re-reads did not warrant a label change. Private material remains in the managed SUM-159 IncuCyte reports folder under the task ID.
