#!/usr/bin/env bash
# Builds everything, checks that the GPU reproduces the CPU bit for bit, times both and draws the figure.
# Usage: tools/run_gpu.sh [pulses per session, default 1e9]
# The default needs about 3.3 GB of free GPU memory. Much above 1e9 the shortest links exceed the 2^27 transform limit.
# If nvcc is missing, the CUDA 13 compiler is downloaded into .tools; it needs driver 580 or newer.
set -euo pipefail
cd "$(dirname "$0")/.."
pulses=${1:-1e9}
out="results/$(date +%Y%m%d_%H%M)"
tools=$PWD/.tools
nvidia-smi >/dev/null || { echo "nvidia-smi failed: no NVIDIA GPU is visible here"; exit 1; }

need=()
command -v cmake >/dev/null || need+=(cmake)
command -v ninja >/dev/null || need+=(ninja)
command -v nvcc >/dev/null || need+=("nvidia-cuda-nvcc==13.5.*" "nvidia-cuda-crt==13.5.*" "nvidia-nvvm==13.5.*"
                                     "nvidia-cuda-runtime==13.5.*")
python3 -c "import matplotlib" 2>/dev/null || need+=(matplotlib)
export PYTHONPATH="$tools${PYTHONPATH:+:$PYTHONPATH}"
export PATH="$PATH:$tools/bin:$tools/nvidia/cu13/bin"
if [ ${#need[@]} -gt 0 ] && [ ! -e "$tools/.done" ]; then
  echo "== installing ${need[*]} into .tools"
  python3 -m pip install --quiet --upgrade --target "$tools" "${need[@]}"
  if [ -d "$tools/nvidia/cu13" ]; then ln -sfn lib "$tools/nvidia/cu13/lib64"; fi  # nvcc looks in lib64
  touch "$tools/.done"
fi

mkdir -p "$out"
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv | tee "$out/gpu.csv"
cmake -G Ninja -B build-gpu -S . -DCMAKE_CUDA_ARCHITECTURES="${CUDA_ARCH:-native}" >"$out/configure.txt"
cmake --build build-gpu
ctest --test-dir build-gpu --output-on-failure | tee "$out/tests.txt" || echo "SOME TESTS FAILED, see $out/tests.txt"
build-gpu/test_gpu | tee "$out/test_gpu.txt"
echo "== the same session on both"
build-gpu/qkdlink --km 30 --pulses 4e8 --backend cpu | tee "$out/cpu.json"
build-gpu/qkdlink --km 30 --pulses 4e8 --backend gpu | tee "$out/gpu.json"
echo "== distance sweep, $pulses pulses per session"
python3 tools/sweep.py build-gpu/qkdlink "$out" "$pulses" gpu | tee "$out/table.md"
echo "done: $out"
