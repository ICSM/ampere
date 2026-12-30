#!/usr/bin/env bash
# W6.16: run ampere's GPU rows (tests/gpu) on one A100. Submitted by
# scripts/cluster/run.sh, which exports the variables below and names the log
# with --output. No partition, account or QoS is named, by site policy: the
# cluster that runs this is the cluster of the login host it was submitted from.
#
# Required environment (exported by run.sh): AMPERE_REPO, AMPERE_PIXI_HOME,
# AMPERE_TAG, AMPERE_CLUSTER_NAME. Optional: AMPERE_MODULES (space-separated),
# AMPERE_NUFFT (the directory `run.sh nufft` filled).
#SBATCH --job-name=ampere-gpu-rows
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
# W8.7: the solver table's cells (tests/gpu/test_solver_table.py) take most of this;
# the smoke rows alone needed minutes. W8.37 added a second assembly to one solver of it.
#SBATCH --time=03:00:00
#SBATCH --output=ampere-gpu-rows-%j.log
set -euo pipefail

: "${AMPERE_REPO:?not set -- submit through scripts/cluster/run.sh}"
: "${AMPERE_PIXI_HOME:?not set -- submit through scripts/cluster/run.sh}"
: "${AMPERE_TAG:?not set -- submit through scripts/cluster/run.sh}"

# The CUDA 12 wheels (torch cu126, jax[cuda12]) bundle their libraries and need
# only a driver at or above this floor (NVIDIA's CUDA 12 minor-version
# compatibility). Below it the rows would skip or fail for a reason that has
# nothing to do with ampere, so the job refuses to continue.
DRIVER_FLOOR=525

echo "== ampere GPU rows: tag ${AMPERE_TAG}, cluster ${AMPERE_CLUSTER_NAME:-unknown}, job ${SLURM_JOB_ID:-none} on $(hostname -s), $(date -u +%Y-%m-%dT%H:%M:%SZ)"

# 1. What this node actually has -- first, so the log records it whatever follows.
echo "== nvidia-smi"
nvidia-smi
echo "== module spider cuda"
# Lmod writes its listing to stderr; the log wants it. Not fatal if absent.
if command -v module >/dev/null 2>&1; then
  module spider cuda 2>&1 || echo "(module spider found no cuda module)"
else
  echo "(no module command on this node)"
fi

driver="$(nvidia-smi --query-gpu=driver_version --format=csv,noheader | head -n 1)"
driver_major="${driver%%.*}"
echo "== driver ${driver}, floor ${DRIVER_FLOOR}"
if [ "${driver_major:-0}" -lt "$DRIVER_FLOOR" ]; then
  echo "REFUSED: driver ${driver} is below the CUDA 12 wheels' floor (${DRIVER_FLOOR}). Re-solve the gpu environment against what nvidia-smi reports (docs/development.md, 'The GPU rows on the cluster')." >&2
  exit 3
fi

# 2. Modules, if the local config named any (module lines belong here, never in dotfiles).
if [ -n "${AMPERE_MODULES:-}" ]; then
  # shellcheck disable=SC2086  # deliberate word-splitting: a list of module names
  module load ${AMPERE_MODULES}
  echo "== loaded: ${AMPERE_MODULES}"
fi

# 3. The rows.
export PIXI_HOME="$AMPERE_PIXI_HOME"
export PIXI_CACHE_DIR="$AMPERE_PIXI_HOME/cache"
export OMP_NUM_THREADS=4
# W8.37: the CUDA builds of the non-uniform FFT, ahead of the environment's CPU ones.
if [ -d "${AMPERE_NUFFT:-/nonexistent}" ]; then
  export PYTHONPATH="$AMPERE_NUFFT${PYTHONPATH:+:$PYTHONPATH}"
  echo "== non-uniform FFT: $(ls "$AMPERE_NUFFT" | tr '\n' ' ')"
else
  echo "== non-uniform FFT: none installed (run.sh nufft); its rows will skip"
fi
cd "$AMPERE_REPO"
echo "== checkout: $(git describe --tags --always) ($(git rev-parse HEAD))"
out="$(mktemp)"
trap 'rm -f "$out"' EXIT
set +e
# --frozen: run exactly the installed, locked environment. Without it `pixi run`
# re-checks every environment against the manifest first, trips on pixi #7024
# (the editable project's `torch` extra against the lock's PyTorch index) and
# tries to re-solve `sbi` on a compute node with no network -- job 18040399
# (2026-10-05) died that way before a single row ran.
# -rs: a row that skipped for want of a library says which.
"$AMPERE_PIXI_HOME/bin/pixi" run --frozen -e gpu gpu -q -rs --tb=short -p no:cacheprovider 2>&1 | tee "$out"
status="${PIPESTATUS[0]}"
set -e
echo "== pytest exit status ${status} (tag ${AMPERE_TAG}, job ${SLURM_JOB_ID:-none})"
# The summary line last, so `tail -n 1` of the log is the line the status row quotes.
grep -E '[0-9]+ (passed|failed|skipped|error)' "$out" | tail -n 1 || echo "(no pytest summary line found)"
exit "$status"
