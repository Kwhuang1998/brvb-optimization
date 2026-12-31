# Néel ansatz with loop-gas sampling

Use this route to optimize the same three parent coordinates as [ansatz/permanent](../permanent) on larger bipartite lattices with nonnegative weights. Run from the repository root:

```sh
make L=8 ansatz/loopgas
mkdir -p runs
mpirun -n 2 bin/ansatz-loopgas-L8 ansatz/loopgas/example.in runs/parent-loop8
```

L must be even and at least 6. The input specifies a parent state. The program computes the initial amplitudes at the selected L. The [sampler](../../common/loopgas/coverings.f90) makes two worm updates and recolors the transition loops at each step. The [measurement code](../../common/loopgas/loop_sample.f90) contracts the bond derivatives with the parent Jacobian through the [shared estimator](../../common/statistics.f90). A sampled negative weight stops the run.
