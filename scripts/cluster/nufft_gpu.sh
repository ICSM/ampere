#!/usr/bin/env bash
# W8.37: the CUDA builds of the non-uniform FFT, for EquispacedFourierGP's GPU rows.
# Runs on a LOGIN node (it needs the network), fed by `scripts/cluster/run.sh nufft`.
#
#   cufinufft     what the torch backend calls: a wheel from PyPI (CUDA 12, about 90 MB
#                 to download and 300 MB installed)
#   jax-finufft   what the jax backend calls: BUILT FROM SOURCE, because PyPI's wheel
#                 is for the CPU. Needs nvcc and a C++ compiler, from the modules named
#                 by `nufft_modules` in config.yaml; ten minutes or so of compiling.
#
# Both go into a directory of their own, ahead of the gpu environment on
# PYTHONPATH in the job (gpu_rows.sbatch), so the locked environment is not touched
# and deleting the directory undoes everything. Neither is a dependency of ampere.
#
# Required environment (exported by run.sh): AMPERE_REPO, AMPERE_PIXI_HOME, AMPERE_NUFFT.
# Optional: AMPERE_NUFFT_MODULES (space-separated); AMPERE_CUDA_ARCH, the compute
# capability to build jax-finufft for (default 80, the A100's).
set -euo pipefail
: "${AMPERE_REPO:?not set -- run through scripts/cluster/run.sh}"
: "${AMPERE_PIXI_HOME:?not set -- run through scripts/cluster/run.sh}"
: "${AMPERE_NUFFT:?not set -- run through scripts/cluster/run.sh}"

if [ -n "${AMPERE_NUFFT_MODULES:-}" ]; then
  # shellcheck disable=SC2086  # deliberate word-splitting: a list of module names
  module load ${AMPERE_NUFFT_MODULES}
fi
export PIXI_HOME="$AMPERE_PIXI_HOME" PIXI_CACHE_DIR="$AMPERE_PIXI_HOME/cache"
export UV_CACHE_DIR="$AMPERE_PIXI_HOME/cache/uv"
python="$AMPERE_REPO/.pixi/envs/gpu/bin/python"
[ -x "$python" ] || { echo "nufft_gpu: no gpu environment at $python -- run the bootstrap first" >&2; exit 1; }

# uv, cmake and ninja come through `pixi exec`, so nothing is added to any environment.
# Their versions and cufinufft's are pinned: two runs of this script install the same.
install() {
  "$AMPERE_PIXI_HOME/bin/pixi" exec --spec "uv==0.14.0" --spec "cmake==4.5.1" --spec "ninja==1.13.2" -- \
    uv pip install --python "$python" --target "$AMPERE_NUFFT" --no-deps "$@"
}

echo "nufft_gpu: cufinufft into $AMPERE_NUFFT"
install 'cufinufft==2.6.0'

if command -v nvcc >/dev/null 2>&1; then
  echo "nufft_gpu: building jax-finufft with $(nvcc --version | tail -n 1)"
  # The version the gpu environment has locked, so only the build differs.
  version="$("$python" -c 'import importlib.metadata as m; print(m.version("jax-finufft"))')"
  # From config.yaml's cuda_arch: the login node has no GPU to ask.
  CMAKE_ARGS="-DJAX_FINUFFT_USE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=${AMPERE_CUDA_ARCH:-80}" \
    install --reinstall --no-binary jax-finufft "jax-finufft==$version"
  built="$(ls "$AMPERE_NUFFT"/jax_finufft/jax_finufft_gpu*.so)"
  # The job loads only config.yaml's `modules`. A CUDA library listed here that the
  # jax wheels do not bring has to be made visible to it by naming its module there.
  echo "nufft_gpu: built $built, which needs"
  ldd "$built" | grep -iE 'cuda|cufft|nvidia|not found' || echo "  no shared CUDA library"
else
  echo "nufft_gpu: no nvcc, so jax-finufft is NOT built and jax's transform rows will skip." >&2
  echo "  Name a CUDA 12 toolkit module (and a compiler) in config.yaml's nufft_modules." >&2
fi
echo "nufft_gpu: done. Next: scripts/cluster/run.sh submit <tag>"
