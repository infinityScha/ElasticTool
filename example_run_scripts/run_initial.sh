#!/usr/bin/env bash
set -euo pipefail
# Wrapper to run the initial-structure creation script
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

echo "Running InitialStructureCreation.jl from $SCRIPT_DIR"
echo "Output will be written to results/initial_structure/"

# Run with the repository root as working dir so includes resolve
julia --threads=8 InitialStructureCreation.jl # you can change the number of threads

echo "Done. Check results/initial_structure/ and results/initial_structure/states/"
