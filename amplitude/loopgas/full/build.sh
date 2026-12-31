#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
src="$root/amplitude/loopgas/full"
FC=${MPIFC:-mpifort}
read -r -a flags <<< "${FFLAGS:--O3 -ffree-line-length-none -fno-fast-math -ffp-contract=off -fwrapv}"
mkdir -p "$root/build/loop64" "$root/bin"
cd "$root/build/loop64"
objects=()
for name in 00_bvmc_precision optimization_guards rvb_input rvb_core loop_gradient rvb_lbfgs torus_spin_bits loop_scan_mpi; do
  "$FC" "${flags[@]}" -c "$src/src/$name.f90" -o "$name.o"
  objects+=("$name.o")
done
"$FC" "${flags[@]}" "${objects[@]}" -o "$root/bin/loop64"
"$FC" "${flags[@]}" "$src/tests/check64.f90" 00_bvmc_precision.o torus_spin_bits.o loop_gradient.o -o "$root/bin/check64"
"$FC" "${flags[@]}" "$src/tests/check_guards.f90" 00_bvmc_precision.o optimization_guards.o -o "$root/bin/check-guards"
"$FC" "${flags[@]}" "$src/examples/seed64.f90" -o "$root/bin/seed64"
