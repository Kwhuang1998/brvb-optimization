# Reading a run

## Projected shell and parent scans

A row in `trace.csv` is one batch at a fixed parameter vector. `scan.csv` contains one independent measurement per completed point. Values are in units of J₁, which is fixed to 1. Empty fields indicate quantities that were not computed.

| Column | Meaning |
| --- | --- |
| point, J2, J3 | One-based point index in file order, J₂/J₁ and J₃/J₁ |
| batch, kind | One-based batch index within the point and either `train` or `independent` |
| seed, draws, updates | Batch seed before adding the MPI rank, total retained samples, number of optimizer steps requested so far |
| E_site, SE | Projected energy per site and its leave-one-rank-out jackknife standard error |
| guide_ratio | Sample mean of the target-to-guide weight ratio in this estimator |
| weight_ESS | (Σw)²/Σw². This diagnoses weight concentration and does not correct for Markov-chain autocorrelation. |
| grad_max | Maximum absolute raw energy gradient over optimized coordinates |
| excess_2SE | Maximum of zero and the absolute projected gradient minus two standard errors, over the free directions |
| status | `pending`, `MC_pass` or `limit_unconfirmed` |
| w2, w3, h | F₂/ξΓ, F₃/ξΓ, ωΓ/ξΓ in the parent model |
| lambda_P1, F2_P1, F3_P1 | Parent parameters normalized to P₁ |
| gap_L_lambda, kx_index, ky_index | Minimum parent spinon energy divided by λ and the integer momentum indices in units of 2π/L. This is not the projected spin gap. |
| a_m_n | A-to-B amplitude for the displacement shell (m,n), normalized to a₁₀ = 1 |
| grad_*, se_* | Derivatives of the energy per site in the chosen coordinates and their jackknife errors |

For permanent sampling, `acceptance` counts accepted proposals among all post-burn-in attempts. `negative_weight` is the normalized weight of negative wave-function amplitudes in the Marshall gauge. Its error is `negative_weight_SE`. The reported `marshall_sign` equals 1 − 2 × negative_weight. It is distinct from the sign of a double-covering weight.

Loop-gas review batches add `S_pipi` and `S_pipi_SE`. For loop lengths ℓ counted in sites the estimator is 3Σℓ²/(4N). A negative sampled weight stops the scan. `STOP_negative.txt`, `STOP_cover.csv` and `STOP_amplitudes.csv` give the point, random stream, two ordered matchings and normalized amplitudes. The interrupted point has no summary row.

### Statistical check

The two batches used for the check evaluate the same state with different seeds. After at least three updates, both values of `excess_2SE` must be below or equal to the input tolerance. At the lower bound h = 0 an uphill derivative toward positive h is removed. The difference in energies per site must not exceed 3.5 times the quadrature sum of their standard errors plus 0.00002.

The last review can use one batch beyond the nominal limit. If it does not pass, the program marks the point `limit_unconfirmed` and continues from its final parameters. Two MPI ranks are adequate for a software check, but give a poor uncertainty estimate. Check longer chains, more ranks and independent initial states before interpreting phase boundaries.

## Full Fortran optimizer

The [full driver](../amplitude/permanent/full) has its own namelist, sampling budget and convergence criteria. Read `status.json`, `measurement.json` and the per-point histories. In this driver `base_samples` and `measure_samples` count samples **per rank**.

## Independent-bond loop solver

The [64-site solver](../amplitude/loopgas/full) writes one row per optimization epoch in `epochs.csv`. Its signed denominator, noise guards and checkpoint layout are specific to that driver. The two independent-bond examples use `&scan` and `&job` namelists respectively.
