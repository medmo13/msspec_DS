#!/bin/bash
# Rebuild MsSpec Fortran bindings + reinstall Python package
# Location: msspec_standard
set -e
ROOT="$(cd "$(dirname "$0")" && pwd)"
SRC="$ROOT/msspec_python3/src"
VENV="$ROOT/_venv"

source "$VENV/bin/activate"
echo "[1/3] Building phagen..."
cd "$SRC/msspec/phagen/fortran"
make all BUILDDIR="$SRC/msspec/phagen/fortran/build" VERBOSE=1

echo "[2/3] Building spec (phd_se/mi/ce, eig_mi/pw, comp_curves)..."
cd "$SRC/msspec/spec/fortran"
make all BUILDDIR="$SRC/msspec/spec/fortran/build" VERBOSE=1

echo "[3/3] Reinstalling Python package (editable)..."
pip install -e "$SRC"

echo "Done. Test with:"
echo "  source $VENV/bin/activate"
echo "  python /tmp/test_msspec_small.py"
echo "  python -m msspec.tests  # needs results.txt, see src/msspec/create_tests_results.py"
