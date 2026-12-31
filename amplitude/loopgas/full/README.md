# Independent-bond loop optimization on 8 × 8

This Fortran MPI solver varies the real antisymmetric bond matrix on the periodic 64-site lattice. The 2,016 entries with i < j are stored in lexicographic order. One reference bond fixes the scale, leaving 2,015 directions. The input can break translation symmetry. The 4 × 4 tiles in the gradient estimator are internal sampling blocks. Single occupancy is imposed across the lattice.

Run this small regression from the repository root.

```sh
make full64
mkdir -p runs
mkdir runs/test64
bin/seed64 > runs/seed64.dat
mpirun -n 2 bin/loop64 amplitude/loopgas/full/examples/square64.nml
```

The generated seed is synthetic. For a physical run supply a text file starting with 64 followed by the 2,016 amplitudes, and use a new output directory. Parameters `low` and `high` count samples per rank. The training algorithm uses a positive guide and signed reweighting. Inspect the denominator and its uncertainty before using any estimate. Small or unresolved denominators invalidate the usual ratio estimate.

The [driver](src/loop_scan_mpi.f90) writes `epochs.csv`, `gradient.dat`, `amplitudes.dat` and a restart checkpoint. Each epoch reports the effective sampling stage, energy per site, uncertainty, gradient diagnostics and update decision. Read `stop.txt` to distinguish a stopping criterion from a budget limit. The eight-epoch example typically ends at `epoch_limit`. An existing checkpoint resumes training for matching settings. Use a distinct directory when changing the physical point or initial state.

The tests cover periodic offsets, all 64 bits of the spin representation, signed permanents and cofactors, tiled derivatives and convergence guards.
