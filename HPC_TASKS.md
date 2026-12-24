# HPC tasks

## scale-track-pilot-20261224

Run a 12-example pilot of independent visual annotation for the SUM-159 tracking review set described in the December 24 work log (90 challenging transitions, 36 random source masks and two disputed-identity questions). Select 12 examples spanning the review set; record their identifiers and sampling rationale.

Use a fresh GPT 6.3 Astra agent if available and report the actual model used. Its objective is to manually determine the most plausible sequence of biological events and cell identities for each example. Let it decide what image evidence, frames, crops, segmentation information, and surrounding context it needs; encourage it to consider inspecting all relevant images rather than limiting it to a predefined view. Make independent interpretations before comparing with tracker predictions. Report uncertainty where the evidence does not resolve identity.

The deliverable is an image-first PDF for Richard's review, showing the relevant annotated microscopy crops and making the visual case for each of the 12 assignments, with enough context to understand why the proposed event sequence is plausible. Include identifiable case references, and retain the annotations in a reusable form for subsequent benchmarking. This is a pilot only; report time/effort and any lessons for scaling to the full review set. Use existing data and the current allocation; do not launch a full-set review or rerun the entire tracking campaign.

Commit the completed PDF to this branch if the crops and annotations are publishable under the project's existing data rules. Otherwise retain the complete PDF in managed research storage and commit a concise status and retrieval reference suitable for the public repository. Return the result using the AgentHub `[HPC result]` convention and add a brief dated work-log entry.
