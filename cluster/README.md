# Central-bond C9 projection

The periodic Gaussian parent lives on an L × L square. The open 3 × 3 observation window contains nine sites. The [projection kernel](src/c9_projection.f90) enforces one boson per site inside the window after tracing out the environment. The result is generally a mixed state.

## Run

From this directory, run a short seven-family scan and evaluate two stored VBC shapes on L = 48.

```sh
make
mkdir -p out
bin/scan_central configs/smoke.nml
bin/evaluate_central 48 0.155 0.540 5 0.19413339066733204 0.15126929389129334 -0.010678944859489989 0.18281040695778283
bin/evaluate_central 48 0.325 0.480 6 0.300788082898089 0.10804288404997026 0.061085195836687756
make test
```

The [point](configs/point.nml) and [large grid](configs/fine161_L48.nml) specify the central-bond energy and allow F₂ and F₃ to vary even on the coupling axes. Use one thread per process. For independent cuts set distinct prefixes. Existing prefix files are replaced. The grid is expensive and the supplied tests run only small cases.

## Family coordinates

The single-point syntax is `evaluate_central L J2 J3 family x1 ...`. For spiral families q is in **radians**. The finite-grid mean-field program uses q/π.

| ID | Family | Active coordinates |
| --- | --- | --- |
| 1 | neel | F₂ F₃ |
| 2 | stripe | P₂ F₁ F₃ |
| 3 | axial | P₂ P₃ F₁ F₂ F₃ q |
| 4 | diagonal | P₂ P₃ F₁ F₂ F₃ q |
| 5 | columnar | F₂ F₃ ν dₓ |
| 6 | plaquette | F₂ F₃ d, with dₓ = dᵧ = d and ν = 0 |
| 7 | mixed | F₂ F₃ ν dₓ dᵧ |

The [parent](src/mf_parent.f90) solves the unprojected mean density constraint whenever the parameters change. For the VBC families the horizontal and vertical pair fields alternate on a 2 × 2 cell. Four translated windows are normalized individually and averaged. The [energy estimator](src/mf_c9_model.f90) uses the four first- and four second-neighbor bonds incident on the central site and two third-neighbor bonds with midpoint at the center. The six directional counts are 2, 2, 2, 2, 1, 1. The estimate is not a variational upper bound for the fully projected bulk problem.

## Results

The fixed-state executable prints a return code followed by energy, unprojected Wick energy, λ, parent gap, density error, Dₓ, Dᵧ, minimum and maximum projection probabilities, and the spin-symmetry diagnostic. Subsequent rows contain the gradient, densities, four sublattice bond records, anchor energies and timings.

- `*_best.csv` includes one optimized result per family, plus status, projected gradient, number error and projection probabilities. Status 0 indicates convergence. The short smoke run deliberately limits iterations.
- `*_starts.csv` keeps separate starts and final parameters. Optional `extra_seed_file` rows contain J₂ J₃ family_id x₁ … x₆, with zeros in unused slots. The public grid uses built-in and random starts. Historical cross-grid seed banks are excluded.
- `*_bonds.csv` gives the four sublattices and six directed correlations in x, y, x+y, x−y, 2x, 2y order. Averaging over the four sublattices and weighting each direction by its coupling reproduces `eC9`.
