#!/usr/bin/env bash
# Run only small regression problems. All output stays under build/.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
read -r -a mpi <<< "${MPIEXEC:-mpirun}"
np=${NP:-2}
[[ $np =~ ^[2-8]$ ]] || { echo 'Use NP=2..8 for these tests.'; exit 2; }
run_mpi() { "${mpi[@]}" -n "$np" "$root/bin/$1" "${@:2}"; }
work=$(mktemp -d "$root/build/test.XXXXXXXX")
cd "$work"
ln -s "$root/amplitude" amplitude
mkdir -p runs/test-full/point_001_J2_0.500000_J3_0.120000 runs/test64
for mode in ansatz amplitude; do
  for backend in permanent loopgas; do
    name=$mode-$backend
    exe=$name
    if [[ $backend == loopgas ]]; then exe=$name-L6; fi
    run_mpi "$exe" "$root/$mode/$backend/example.in" "$name"
    "$root/bin/check-run" "$name"
  done
done
printf '%s\n' 'control 512 128 2 101 0.0002' 'bonds -1 1 1' 'point 0 0' > signed.in
if run_mpi amplitude-loopgas-L6 signed.in sign > sign.log 2>&1; then exit 1; fi
grep -q 'negative_loop_weight' sign/STOP_negative.txt
test "$(wc -l < sign/scan.csv)" -eq 1
test "$(wc -l < sign/STOP_cover.csv)" -eq 37
printf '%s\n' 'control 512 128 2 101 0.0002' 'bonds 1 1 1' 'point 0 0' 'point 0.1 0.02' > two.in
run_mpi amplitude-loopgas-L6 two.in two
test "$(wc -l < two/scan.csv)" -eq 3
test "$(sed -n '2p' two/scan.csv | cut -d, -f27-30)" = "$(sed -n '5p' two/trace.csv | cut -d, -f27-30)"
cp two/scan.csv saved.csv
if run_mpi amplitude-loopgas-L6 two.in two > overwrite.log 2>&1; then exit 1; fi
cmp saved.csv two/scan.csv
run_mpi check-full
run_mpi full-amplitude amplitude/permanent/full/examples/square16.nml
test -s runs/test-full/point_001_J2_0.500000_J3_0.120000/measurement.json
test "$(wc -l < runs/test-full/point_001_J2_0.500000_J3_0.120000/parameters.csv)" -eq 120
"$root/bin/seed64" > runs/seed64.dat
run_mpi loop64 amplitude/loopgas/full/examples/square64.nml
test -s runs/test64/stop.txt
test "$(wc -l < runs/test64/amplitudes.dat)" -eq 2017
echo "PASS four MPI scans, sign stop, continuation, output guard, 4x4 and 8x8 independent bonds"
