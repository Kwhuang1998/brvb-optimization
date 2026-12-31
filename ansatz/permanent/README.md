# Néel ansatz with permanent sampling

Use this 6 × 6 solver to vary the three parent coordinates when the signs of the real A–B bonds matter. From the repository root:

```sh
make ansatz/permanent
mkdir -p runs
mpirun -n 2 bin/ansatz-permanent ansatz/permanent/example.in runs/parent-spin
```

The initial state uses `parent w2 w3 h` with w₂ = F₂/ξΓ, w₃ = F₃/ξΓ and h = ωΓ/ξΓ. The [parent model](../../common/model.f90) normalizes each bond shell by a₁₀ and differentiates the normalization. The [spin estimator](../../common/permanent/spin_sample.f90) then contracts the permanent derivatives with the parent Jacobian.

The [permanent kernel](../../common/permanent/permanent.f90) splits each spin configuration into two complementary submatrices and computes exchange amplitudes with their cofactors. Each retained sample follows six exchange proposals. See the [output columns](../../docs/outputs.md) for sign and sampling diagnostics.
