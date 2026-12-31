#!/usr/bin/env bash
# Run from the repository root. Keep module and object files out of the source tree.
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
src="$root/amplitude/permanent/full"
FC=${MPIFC:-mpifort}
read -r -a flags <<< "${FFLAGS:--O3 -cpp -ffree-line-length-none -fno-fast-math -ffp-contract=off}"
if [[ $(uname -s) == Darwin ]]; then libs=(-framework Accelerate); else libs=(-llapack -lblas); fi
if [[ -n ${LAPACK_LIBS:-} ]]; then read -r -a libs <<< "$LAPACK_LIBS"; fi
mkdir -p "$root/build/full" "$root/bin"
cd "$root/build/full"
objects=()
for file in \
    kernels/00_bvmc_precision.f90 \
    src/00_rvb_timing.f90 \
    kernels/01_bvmc_config.f90 \
    kernels/02_bvmc_model.f90 \
    kernels/03_bvmc_permanent.f90 \
    kernels/04_bvmc_exchange_cache.f90 \
    kernels/06_bvmc_batched_exchange.f90 \
    src/01_rvb_amplitude.f90 \
    src/02_rvb_observables.f90 \
    src/02a_rvb_exchange_sum.f90 \
    src/02b_rvb_full_support.f90 \
    src/03_rvb_sr.f90 \
    src/03a_rvb_lbfgs.f90 \
    src/03b_rvb_sample_policy.f90 \
    src/03c_rvb_step_policy.f90 \
    src/03d_rvb_sd.f90 \
    src/03e_rvb_stop_policy.f90 \
    src/04_rvb_sampling.f90 \
    src/05_rvb_objective.f90 \
    src/05a_rvb_candidates.f90 \
    src/05_native_io.f90 \
    src/05b_rvb_amplitude_sign.f90
do
    obj=$(basename "${file%.f90}").o
    "$FC" "${flags[@]}" -c "$src/$file" -o "$obj"
    objects+=("$obj")
done
"$FC" "${flags[@]}" "$src/src/06_native_scan.f90" "${objects[@]}" "${libs[@]}" -o "$root/bin/full-amplitude"
"$FC" "${flags[@]}" "$src/tests/test_online_diagnostics.f90" "${objects[@]}" "${libs[@]}" -o "$root/bin/check-full"
