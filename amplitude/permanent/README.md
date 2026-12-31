# Bond amplitudes with permanent sampling

The default Fortran driver optimizes the three independent A–B shells on the 6 × 6 periodic lattice. The wave-function amplitudes may have either sign. Run from the repository root:

```sh
make amplitude/permanent
mkdir -p runs
mpirun -n 2 bin/amplitude-permanent amplitude/permanent/example.in runs/bonds-spin
```

The `bonds` row specifies a₂₁, a₃₀, a₃₂ with a₁₀ = 1. A `parent` row can supply the starting state instead. The optimizer differentiates with respect to the shells themselves.

For independent bonds and spontaneous lattice symmetry breaking, use the [full Fortran solver](full). It implements both unrestricted real bonds and the A–B subset without tying sites together by translations.
