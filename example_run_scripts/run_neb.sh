#!/usr/bin/env bash
set -euo pipefail
# Wrapper to run the NEB / path minimization script
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

if [ "$#" -lt 1 ]; then
  echo "Usage: $0 <dummy> [aggressive]"
  echo "The first argument can be any placeholder (script checks ARGS[2])."
  echo "Pass 'aggressive' as the second argument to enable aggressive mode, highly recommended for stability for hemifused vesicles, it ensures frequent remeshing in the first 3000 steps."
  exit 1
fi

if [ "$#" -ge 2 ]; then
  echo "Running MinimizePath.jl with aggressive flag: $2"
  julia --threads=8 MinimizePath.jl "$1" "$2" # you can change the number of threads
else
  echo "Running MinimizePath.jl"
  julia --threads=8 MinimizePath.jl "$1" no # you can change the number of threads
fi

echo "Done. Check results/path/"
