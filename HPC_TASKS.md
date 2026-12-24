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
