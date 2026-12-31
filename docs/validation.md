# Validation

These are software checks with small inputs. They do not establish convergence of a phase boundary.

## Reference calculations

`make check` compares the normalized Néel amplitude derivatives to finite differences, including the one-sided derivative at h = 0. It tests 864 spin exchanges and compares complementary permanents with a separate signed 18 × 18 spin-basis calculation. The loop energy is checked by explicit counting on 12 coupling points. The 8 × 8 tests check 2,016 pair indices, periodic translations, tile gradients and all cofactors of a small permanent.

The mean-field tests verify particle number, Wick contractions, analytic gradients, endpoint identities and 100 independent LAPACK diagonalizations. [Four fixed continuum inputs](../meanfield/configs/continuum.in) use Gauss order 112. The corresponding energies and condensate densities are stored in the [reference test](../meanfield/tests/continuum.f90).

The [central-bond test](../cluster/tests/central.f90) evaluates two previously optimized shapes on a periodic 48 × 48 parent. It compares the energy, both dimer orders, the four window energies and the reconstruction from the six bond directions.

| C9 state | J₂/J₁ | J₃/J₁ | Reference energy per site |
| --- | ---: | ---: | ---: |
| Columnar | 0.155 | 0.540 | −0.5007625988985275 |
| Plaquette | 0.325 | 0.480 | −0.4738991929479556 |

## MPI checks

`make test` runs the four projected scans, tests negative-weight termination, continuation across couplings and refusal to overwrite a previous scan. It also runs an independent-bond 4 × 4 permanent example and a short 8 × 8 signed loop optimization. Each accepts its own input format.

At release, the two-rank 6 × 6 examples were compared against the previous implementation using seed 2711, 512 total draws per batch, 128 burn-in steps per rank and four training batches followed by an independent batch. The largest difference in E/N over those permanent trajectories was below 5 × 10⁻¹⁶. All numerical columns matched for both loop-gas trajectories at L = 6 and L = 8, with the latter initialized from the parent example. Compiler, MPI or arithmetic changes may alter individual stochastic paths.

The 5 × 5 mean-field smoke grid gave identical energies on every one of its 100 branches with two OpenMP threads and with two single-threaded MPI ranks. Both the continuum and C9 fixed-state tests agreed with the archived values within 10⁻¹². The local continuum fit uses projected BFGS. Fixed-state agreement does not imply identical optimization histories.

A separate continuation test used an odd batch size of 1,025, two ranks, 161 burn-in steps per rank, seed 18437 and the initial state from the parent example. The scan visited (J₂,J₃) = (0.30,0.25) and (0.32,0.285). All four routes kept the same batch types and statuses as the reference. The largest absolute differences over the 40 batches were below 3 × 10⁻¹⁵ for the energy per site, 3 × 10⁻¹³ for the gradients and 8 × 10⁻¹⁴ for the normalized amplitudes.
