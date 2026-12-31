# Independent-bond optimizer

This MPI Fortran driver optimizes real antisymmetric RVB bond amplitudes on a periodic square or rectangular lattice with an even number of sites up to 36. It allows translation symmetry breaking. The permanent order is at most 18.

Run this 4 × 4 integration example from the repository root. The parent output directory and the point directory must both exist. Use an unused path to avoid overwriting an earlier run.

```sh
make full
mkdir -p runs
mkdir runs/test-full
mkdir runs/test-full/point_001_J2_0.500000_J3_0.120000
mpirun -n 2 bin/full-amplitude amplitude/permanent/full/examples/square16.nml
```

The example uses small sample counts and six optimization epochs. A result marked `needs_more_optimization` or `quality_pass=false` is expected at this budget. Read the [driver](src/06_native_scan.f90) for all namelist fields and their compatibility checks.

### Choosing a parameter space

- `space='B'` keeps opposite-sublattice bonds and sets same-sublattice bonds to zero.
- `space='C'` admits all i < j. For N sites this gives N(N−1)/2 − 1 optimized coordinates, after fixing the first bond to one.
- The seed file starts with N followed by real amplitudes in (1,2), (1,3), …, (1,N), (2,3), … order. The reference amplitude must be nonzero. The executable rescales the vector by this amplitude.
- `optimizer` accepts `LBFGS`, `SR`, `SD` and `SRANGLE`. Some modes require specific stopping options. Use `full_support=.true.` for J₃ ≠ 0.
- `base_samples` and `measure_samples` count draws per MPI rank. Choose counts divisible by `blocks`. For scans create an output subdirectory for each point using the one-based index and the two couplings formatted as in the example.

### What to inspect

`status.json` records progress. The point folder contains `parameters.csv` for the active pair indices, `epochs.csv` for optimization history, `measurement.json` for the independent energy estimate and `independent_amplitudes.dat` for the evaluated state. Read `quality_pass` before interpreting an estimate. To resume from checkpoints, use the same rank count, compatible compiler and input convention.

The example uses a test seed with both same- and opposite-sublattice terms.
