# Working in this branch

Read [WORKLOG.md](WORKLOG.md) for current work. At meaningful handoffs, add a short dated entry at the top covering progress, decisions and what remains in progress. Keep the log suitable for public release.

Read RESULTS_OUTLINE.md for scope, DECISIONS.md for model settings and DATA_MANIFEST.md for provenance. The current renderers are listed in tools/verify.py. Older module names remain where the current renderers import shared functions.

Run `python tools/verify.py` after changes and add `--figures` for analysis changes. Preserve independent reference data when experimenting. Use a scratch checkout for full sweeps. The runners can reuse existing files by name. Compare results before updating any baseline.

Keep this checkout usable offline and aim for under 30 MiB of tracked content. Review staged paths and size. Keep private data, movies, internal paths, raw campaigns and generated plots outside Git. If a reference input deliberately changes, stage it, run `python tools/manifest.py`, review the manifest diff and rerun verification. Record changes to the scientific interpretation in DECISIONS.md.
