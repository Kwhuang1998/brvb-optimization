# Mean-field optimization

The four charts are Néel, stripe, axial spiral and diagonal spiral. The first-neighbor pairing amplitude P₁ fixes the scale. The trial fields and the measured contractions are separate quantities. The number constraint fixes λ at the final shape.

## Finite momentum grid

From this directory, run a short 5 × 5 coupling scan on a periodic 16 × 16 background.

```sh
make
mkdir -p out
OMP_NUM_THREADS=2 bin/sqphase configs/smoke.nml
make test continuum-test lapack-test
```

The [single point](configs/point.nml) and [161 × 161 grid](configs/fine161_L48.nml) use L = 48. The latter is computationally expensive. The four single-family executables accept the same namelist. To distribute the grid, use `make mpi` followed by `OMP_NUM_THREADS=1 mpirun -n 2 bin-mpi/sqphase configs/smoke.nml`. Change the output prefix before repeating runs.

- `*_branches.csv` has one row per coupling point and family. `*_best.csv` gives the selected branch. Inspect `status`, `number_error`, `pg_inf` and `amplitude_wall` before comparing energies.
- `E_wick` is the Wick energy per site. `Abar_*` and `Bbar_*` are measured contractions for x, y, x+y, x−y, 2x and 2y. `P2,P3,F1,F2,F3,q_parameter_pi` specify the trial state with q in units of π.
- `gap_trial` and `n_soft` refer to the finite grid. The [checkpoint reader](src/square_io.f90) uses the `*_states.dat` file for continuation.

## Continuum

```sh
bin/bz_scan configs/continuum.in
bin/bz_scan configs/refine.in 25
```

Each row is `family J2 J3 quadrature_order P2 P3 F1 F2 F3 q_over_pi`. Family IDs 1–4 follow the order above. Column values from the finite-grid branch output can be used as starting coordinates. Use explicit zeros for inactive components. The Gauss order controls resolution within each integration triangle. There is no finite lattice size in this calculation.

The [soft-point search](src/soft_points.f90) locates extrema and partitions the periodic Brillouin zone. The [integrator](src/continuum.f90) integrates radially from each extremum. The noncondensed population at the stability edge is `capacity`. For a deficit the code supplies `n0 = 1 − capacity` in the soft modes. Otherwise it solves the number constraint at positive `eta = λ − λ_edge`. The CSV reports the Wick energy, condensate, number residual, edge momentum divided by π, area error, parent spinon gap and number of degenerate maxima.

With no iteration limit, `bz_scan` evaluates the input shape and prints status −1. A positive limit starts a local projected BFGS fit with numerical derivatives. Status 0 means projected-gradient convergence, 1 the iteration limit, 2 a failed line search and 3 a failed gradient evaluation. This Fortran optimizer follows a different line search from the original continuum fits. Compare several starts and quadrature orders near crossings. The four fixed-state regression cases test the integral independently of the optimizer.
