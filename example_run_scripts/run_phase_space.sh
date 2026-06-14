#!/usr/bin/env bash
set -euo pipefail
# Wrapper to run the invagination phase-space script
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

if [ "$#" -ne 4 ]; then
  echo "Usage: $0 <ν_PREV> <ν_CURR> <p0_PREV> <p0_CURR>"
  echo "Example: $0 1.0 1.0 0.3 0.4"
  exit 1
fi

echo "Running ForInvaginationPhaseSpace.jl with args: $*"

julia --threads=8 ForInvaginationPhaseSpace.jl "$1" "$2" "$3" "$4" # you can change the number of threads

echo "Done. Check results/phase_space/$2/$4/"
