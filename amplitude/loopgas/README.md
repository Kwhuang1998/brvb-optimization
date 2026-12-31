# Bond amplitudes with loop-gas sampling

Use nonnegative A–B amplitudes to optimize one independent value per translation and point-group orbit. From the repository root:

```sh
make amplitude/loopgas
mkdir -p runs
mpirun -n 2 bin/amplitude-loopgas-L6 amplitude/loopgas/example.in runs/bonds-loop6
```

The nearest-neighbor amplitude is fixed to one. For an even lattice of side L, list displacements (m,n) in increasing m and then n, with 1 ≤ m ≤ L/2, 0 ≤ n < m and m + n odd. Omit (1,0) from the input. The L = 6 example provides (2,1), (3,0) and (3,2).

For another L, initialize from three parent coordinates and let the program generate the appropriate shells. For example:

```sh
make L=8 amplitude/loopgas
mpirun -n 2 bin/amplitude-loopgas-L8 ansatz/loopgas/example.in runs/bonds-loop8
```

Only the initial state comes from the parent. The optimization updates the shells directly. Check [the sign-stop and output diagnostics](../../docs/outputs.md) before using a scan.

For independent amplitudes on the 8 × 8 torus, see the [full loop optimizer](full). It allows lattice symmetry breaking and has separate signed-weight diagnostics.
