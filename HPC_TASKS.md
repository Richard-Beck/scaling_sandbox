# HPC tasks

## scale-track-pilot-20261224

Run a 12-example pilot of independent visual annotation for the SUM-159 tracking review set described in the December 24 work log (90 challenging transitions, 36 random source masks and two disputed-identity questions). Select 12 examples spanning the review set; record their identifiers and sampling rationale.

Use a fresh GPT 6.3 Astra agent if available and report the actual model used. Its objective is to manually determine the most plausible sequence of biological events and cell identities for each example. Let it decide what image evidence, frames, crops, segmentation information, and surrounding context it needs; encourage it to consider inspecting all relevant images rather than limiting it to a predefined view. Make independent interpretations before comparing with tracker predictions. Report uncertainty where the evidence does not resolve identity.

The deliverable is an image-first PDF for Richard's review, showing the relevant annotated microscopy crops and making the visual case for each of the 12 assignments, with enough context to understand why the proposed event sequence is plausible. Include identifiable case references, and retain the annotations in a reusable form for subsequent benchmarking. This is a pilot only; report time/effort and any lessons for scaling to the full review set. Use existing data and the current allocation; do not launch a full-set review or rerun the entire tracking campaign.

Richard explicitly authorizes publication of this pilot PDF, including its SUM-159 microscopy crops, annotations, and unpublished pilot findings, in the public Scaling Sandbox repository. This specific authorization overrides the general restriction on publishing unpublished results for this deliverable. Commit the complete image-first PDF to the `streamlined` branch. Please start promptly and aim to deliver within one to two hours of receiving the task; report any blocker or delay. This is a correction to the existing request, not a second pilot; if already assigned, relay the authorization and timing expectation to the same worker. Return the result using the AgentHub `[HPC result]` convention and add a brief dated work-log entry.

### Result — 24 December 2026

Completed [the 12-case pilot](reviews/sum159-tracking-pilot.pdf) on revision `45c30b2`. The fresh GPT-6.3 Astra reviewer spent about six minutes on selection, image inspection and annotation. See pages 14–17 for the disputed identity, tracker comparison, sampling and reuse instructions. Download the PDF to access the attached `annotations.json`.
