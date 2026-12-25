# Graph refinement and replication

[Report](README.md) · [Adjudication](adjudication.md) · [Saved objectives and counterfactuals](diagnostics.md) · [Development trials](development.csv)

## Design

The 18 movies each have 186 frames. Before new tuning we set aside the last field in lexicographic order in each well (A1_25, A2_31, A3_35, B1_25, B2_44, B3_25). Every time point, neighbor and repeated question from a field stays on one side. We used the other 12 fields for diagnosis, visual re-review and candidate selection. The split holds out fields within wells. It cannot separate wells or remove the influence of the earlier review, method-dependent sampling, shared preparation, calibration of the clock from all 18 movies or previous benchmarking.

Scores use the [unchanged protocol](../benchmark/methods.md). In brief, 71 high-confidence questions yield 70 unique transitions. Map masks independently on each side by maximum cardinality at IoU ≥0.50 with summed overlap as the tiebreaker. Count every reviewed source, including neighbors. Exact requires all targets, no spurious arm and no co-parent. A missed source takes precedence over a missing target, then any remaining failures are association errors. No annotation was edited. We chose the highest exact development count within each requested architecture. Unrefined LNS rows help isolate the cost of adding the clock. Tuning here is exploratory, with no adjustment for the number of trials.

## Changes and controls

[build.py](build.py) applies a small source patch to a pinned archive. [trials.py](trials.py) lists every configuration. All spatial evidence, candidate sites and registration are unchanged. No run uses an area term. KL never uses a cell-cycle prior.

- **Replay** disables all changes. **Stop** caps the existing camera cost at 24 pixels divided by eight, allowing an interior track to end or start for three units. **Anchor** charges two for every site whose active state differs from its original state. It rewards keeping initial markers and discourages new markers, up to a constant. **Both** combines those changes.
- The first experiments still produced false forks. **Branch** charges two units per extra daughter in the seed search, allowing a little more travel before independent termination by setting the cap to 32 pixels (four units). KL also charges two per extra parent, treating both directions symmetrically. LNS retains its original ten per extra parent. In a minimum edge cover a star has one matched arm. Only the other leaves pay the extra price. The patch accounts for these prices in both local edits and full rematching. A zero-cost exit can still participate in a profitable match when this avoids a fork charge.
- **Fixed** uses the branch settings with zero spatial sweeps. **Prior** uses the branch settings with three sweeps and the two-unit marker edit cost. **Open** tests the LNS fork fee with the original uncapped endpoints. All other runs retain three full seed sweeps.
- For LNS, [evaluate.py](evaluate.py) compares the seed solution, standard clock and half-weight clock. The last multiplies the cycle log cost by 0.5. All clock refinements freeze terminals and masks, keep the ten-unit merger cost and replace the seed-stage fork fee with the clock. The C107 [local reversal](diagnostics.md) motivated checking the clock weight. No cost is conditional on a particular case, frame or field.

An early version of the fork-fee experiment incorrectly skipped free exits in the savings calculation. Sweep cost checks caught the inconsistency. We discarded that batch, fixed the rule and reran every field in it. The revised cover matches exhaustive edge subset enumeration in 5,000 small tests, including free terminals. Each sweep checks whole-field cost consistency. Clock checks independently reconstruct travel and survival losses.

## Offline check

Run `python3 check_report.py` in this folder to recompute all 88 summary rows from the public case records and display paired gains, losses and field changes. This uses only the Python standard library.

## Replication with managed inputs

Use a fresh directory on managed storage, a C++17 compiler (tested with GCC 8.5), and the [benchmark environment](../benchmark/methods.md). DATA, ANNOTATIONS and CACHE refer to the same frozen data, boundaries and reduced benchmark pairs as before. RUN is a new private output directory. The code reads the solver archive under DATA at `graph/merge/merge_sources.zip` and validates its SHA-256. All other paths below are relative to this directory. Keep assertions enabled. Never reuse old trial directories.

```sh
export DATA ANNOTATIONS CACHE RUN
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p "$RUN/round2"
python3 build.py "$DATA" "$RUN/src"
python3 build.py "$DATA" "$RUN/round2/src"
g++ -O2 -std=c++17 -I "$RUN/src" test_cover.cpp -o "$RUN/test_cover"
"$RUN/test_cover"
python3 check_diagnostics.py
python3 diagnose.py ../benchmark "$DATA" "$ANNOTATIONS"
python3 disputes.py "$DATA" "$ANNOTATIONS"
sbatch --qos=small -c1 --mem=5G --time=00:15:00 --array=0-11 -o "$RUN/first_%A_%a.log" job.sh first
sbatch --qos=small -c1 --mem=5G --time=00:15:00 --array=0-11 -o "$RUN/second_%A_%a.log" job.sh second
```

After both development arrays complete, check the frozen selections against `development.csv`. For the six reserved fields run only the baseline replays and selected candidates.

```sh
python3 compare.py "$CACHE" "$RUN" "$RUN/report" dev
cmp development.csv "$RUN/report/development.csv"
sbatch --qos=small -c1 --mem=5G --time=00:15:00 --array=0-5 -o "$RUN/hold_%A_%a.log" job.sh hold
```

After that array completes, compare the scored rows. The per-case file includes the exact source IDs in `ids`. The script checks replayed per-source match and identity flags and all benchmark counts against the archived references.

```sh
python3 compare.py "$CACHE" "$RUN" "$RUN/report" final
cmp totals.csv "$RUN/report/totals.csv"
xz -dc "$RUN/report/cases.csv.xz" > "$RUN/report/check.csv"
xz -dc cases.csv.xz | cmp - "$RUN/report/check.csv"
```

The managed review folder for SUM-159 IncuCyte 20261219 contains the private task directory `scale-track-refine-20261224`. It holds blind sheets and notes, comparison notes, logs, reduced pairs and seed histories. Use `round2/` for all branch-fee results and held-out replays. Earlier failed trial files at the top level are excluded. Full images stay in the original acquisition.
