# Bosonic RVB ground states

[中文使用说明](README.zh-CN.md)

Fortran programs for the spin-½ square-lattice Heisenberg model with first-, second- and third-neighbor exchange. Couplings are in units of J₁. Energies are per site. The parent lattice is periodic.

## Choosing a calculation

| Calculation | Programs | Variational space |
| --- | --- | --- |
| [Mean field](meanfield) | `sqphase`, `bz_scan` | Four Schwinger-boson families. Finite momentum grid and continuum calculations with an explicit condensate |
| [Cluster projection](cluster) | `scan_central`, `evaluate_central` | Three additional VBC families. Single occupancy on an open 3 × 3 window, with central bonds for the energy |
| Full projection, parent parameters | [Permanent](ansatz/permanent) · [Loop gas](ansatz/loopgas) | Three coordinates of the Néel parent |
| Full projection, bond shells | [Permanent](amplitude/permanent) · [Loop gas](amplitude/loopgas) | Real opposite-sublattice bonds with translations and square point-group symmetry |
| Full projection, independent bonds | [Permanent, up to 36 sites](amplitude/permanent/full) · [Loop gas, 8 × 8](amplitude/loopgas/full) | Real antisymmetric amplitudes. These programs allow translation symmetry breaking |

All four parent and shell drivers enforce single occupancy everywhere. The two independent-bond optimizers also relax the symmetry constraints on the amplitudes. Use them to compare states with different bond patterns.

## Build

Use GNU Make and GNU Fortran with OpenMP. For the full build, install a compatible MPI Fortran wrapper and BLAS/LAPACK. The default macOS link uses Accelerate. The build scripts use Bash. All numerical programs and numerical tests are Fortran.

```sh
git clone https://github.com/Kwhuang1998/brvb-optimization.git
cd brvb-optimization
make -j 3
make test
```

| Target | Builds or runs |
| --- | --- |
| `make meanfield` | Finite-grid optimization and continuum evaluation or refinement |
| `make cluster` | Central-bond C9 solver |
| `make four` | Four projected parent and shell drivers |
| `make full full64` | Independent-bond optimizers |
| `make check` | Derivatives, exchanges, loop estimators, 64-site diagnostics, Wick and C9 references |
| `make test` | All checks and short MPI jobs, including two independent-bond examples and sign and overwrite guards |

Use `MPIFC=mpifort`, `MPIEXEC=mpiexec` and `NP=2` to select a wrapper, launcher and test rank count. Run examples from the indicated folders. The tests store their output under `build/`.

## Short runs

From the repository root, after building the programs, evaluate the four continuum examples and one C9 plaquette state.

```sh
meanfield/bin/bz_scan meanfield/configs/continuum.in
cluster/bin/evaluate_central 48 0.325 0.480 6 0.300788082898089 0.10804288404997026 0.061085195836687756
```

The following four examples run on 6 × 6 tori. Each output directory must be new.

```sh
mkdir -p runs
mpirun -n 2 bin/ansatz-permanent     ansatz/permanent/example.in    runs/ansatz-permanent
mpirun -n 2 bin/ansatz-loopgas-L6    ansatz/loopgas/example.in      runs/ansatz-loopgas
mpirun -n 2 bin/amplitude-permanent  amplitude/permanent/example.in runs/amplitude-permanent
mpirun -n 2 bin/amplitude-loopgas-L6 amplitude/loopgas/example.in   runs/amplitude-loopgas
```

The complementary permanent backend is specialized to 6 × 6. Both loop-gas drivers support even L ≥ 6. For example, use `make L=8 ansatz/loopgas amplitude/loopgas` and initialize from a `parent` record to regenerate the shells.

Each point inherits the preceding state and starts with a fresh L-BFGS history. See the [input example](ansatz/permanent/example.in), [output columns and statistical checks](docs/outputs.md) and [numerical validation](docs/validation.md). Short runs often end at `limit_unconfirmed` or `epoch_limit`. Production studies require independent seeds, longer chains, convergence checks and competing initial conditions.

**Sign conventions.** The spin-basis permanent handles signed wave-function amplitudes. The symmetric loop-gas sampler stops at the first sampled negative two-covering weight. A finite run without a hit cannot establish positivity. The independent-bond loop solver uses a separate signed reweighting scheme.

This repository distributes code, example inputs and regression tests. Production histories, machine-specific submission files and large intermediate matrices are excluded. See [BRVB spin dynamics](https://github.com/Kwhuang1998/brvb-spin-dynamics) for the excitation calculations.
