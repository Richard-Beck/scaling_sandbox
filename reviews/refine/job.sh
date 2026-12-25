#!/bin/bash
# Submit from this directory with the field array specified in methods.md.
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
: "${DATA:?}" "${ANNOTATIONS:?}" "${RUN:?}" "${SLURM_ARRAY_TASK_ID:?}"
group=$1
case "$group" in
    first) split=dev; root=$RUN
        set -- kl_replay lns_replay kl_stop lns_stop kl_anchor lns_anchor kl_both lns_both ;;
    second) split=dev; root=$RUN/round2
        set -- kl_fixed lns_fixed kl_branch lns_branch kl_prior lns_prior lns_open ;;
    hold) split=hold; root=$RUN/round2
        set -- kl_replay lns_replay kl_prior lns_branch ;;
    *) exit 2 ;;
esac
python3 trials.py "$DATA" "$root" "$split" "$SLURM_ARRAY_TASK_ID" "$@"
python3 evaluate.py "$DATA" "$ANNOTATIONS" "$root" "$split" "$SLURM_ARRAY_TASK_ID" "$@"
