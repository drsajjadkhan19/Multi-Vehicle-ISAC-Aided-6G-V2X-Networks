# Handover-Aware Sensing Resource Allocation for Multi-Vehicle ISAC-Aided 6G V2X Networks

[![DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.phycom.2026.103520-blue)](https://doi.org/10.1016/j.phycom.2026.103520)

MATLAB simulation code for the paper

> S. A. Khan, "Handover-Aware Sensing Resource Allocation for Multi-Vehicle ISAC-Aided 6G V2X Networks," *Physical Communication*, Article 103520, 2026. https://doi.org/10.1016/j.phycom.2026.103520

The code reproduces every numerical result in the paper: the optimality-gap comparison (Table 3), the system-level Monte Carlo results (Figs. 2 to 5), the self-interference sensitivity analysis (Table 4), the multipath and estimation-noise analyses, and the operating-regime study (Fig. 6). The results of the full run used in the paper are included in `results/reference`, together with the figures drawn from them.

## Overview

A gNB with a monostatic integrated sensing and communication (ISAC) front end tracks K vehicles and pre-positions the target-cell beam before each handover. The sensing budget of N_s subcarriers is shared among the vehicles. The allocation minimises the expected beam-pointing error at the predicted handover instant, weighted by each vehicle's handover probability:

```
minimise   sum_k  P_HO,k * c_k * n_k^(-beta_k)
subject to sum_k  n_k = N_s,   n_k >= n_min
```

The simulator models

- 3GPP TR 38.901 UMi-Street Canyon propagation at 28 GHz, with a two-state Markov line-of-sight (blockage) process,
- the monostatic radar SNR with optional residual self-interference of the full-duplex front end,
- Cramér-Rao bounds on range and angle, with an optional multipath angular error floor,
- 3GPP TR 37.885 urban-grid mobility,
- a three-mode IMM-EKF tracker (constant velocity and two coordinated turns) with a road-heading prior,
- handover execution with beam pre-positioning, local refinement and codebook sweeping.

## Requirements

- MATLAB (tested with R2026b on macOS). No toolboxes are required.
- GNU Octave 8 or later also runs the simulations (tested with Octave 8.4), but considerably more slowly than MATLAB, and its Monte Carlo results differ slightly from the reference results (see Reproducibility).

## Quick start

```matlab
cd handover-aware-isac-sensing-allocation
addpath tests; smoke_test        % installation check, about one minute
run_all('quick')                 % all experiments with 20 runs per point
run_all                          % full reproduction, 1000 runs per point
```

The figures of the paper can be drawn from the included reference results without running any simulation:

```matlab
addpath src plotting
make_figures('results/reference', 'figures/reference')
```

## Reproducing the paper

| Paper item | Experiment | Output file |
|---|---|---|
| Table 3: excess cost over the DP optimum | `exp_main_results` | `table3_optimality_gap.csv` |
| Fig. 2: allocation profile | `exp_main_results` | `fig2_allocation_profile.csv` |
| Fig. 3: beam-pointing error versus K | `exp_main_results` | `fig3_beam_error_vs_K.csv` |
| Fig. 4: sensing budget sweep | `exp_main_results` | `fig4_sensing_budget.csv` |
| Fig. 5: blockage duration sweep | `exp_main_results` | `fig5_blockage_duration.csv` |
| Scaling exponent beta_k versus range (Section 4.2) | `exp_main_results` | `beta_vs_range.csv` |
| Table 4: residual self-interference | `exp_sensitivity('si', ...)` | `table4_self_interference.csv` |
| Multipath angular error floor (Section 6.1) | `exp_sensitivity('mp', ...)` | `multipath_floor.csv` |
| Estimation noise on beta_k (Section 6) | `exp_sensitivity('betanoise', ...)` | `beta_estimation_noise.csv` |
| Fig. 6: operating regime versus array size | `exp_sensitivity('regime10'/'regime20'/'regime40', ...)` | `fig6_regime_K10.csv`, `fig6_regime_K20.csv`, `fig6_regime_K40.csv` |

`run_all(mode)` writes the CSV files to `results/<mode>` and the figures to `figures/<mode>`, where `mode` is `full` or `quick`. Each CSV file has a header row that names its columns.

### Parallel execution

`run_parallel` starts seven background MATLAB sessions, one per experiment group, on macOS or Linux. Every Monte Carlo run sets its own seed, so the split does not change any number. When all sessions have finished, draw the figures:

```matlab
run_parallel            % or run_parallel('quick')
% ... after the sessions have finished:
run_all('full', {'figures'})
```

### Run time

Measured with MATLAB R2026b on an Apple silicon MacBook Pro, one session:

| Part | 1000 runs per point | 20 runs per point |
|---|---|---|
| `main` (Table 3, Figs. 2 to 5) | about 38 min | under 1 min |
| `sensitivity` (Table 4, Fig. 6 and the other analyses) | about 45 min | about 1 min |

With `run_parallel`, the full reproduction finishes in about 40 minutes.

## Allocation policies

| Name in the code | Rule | Label in the paper |
|---|---|---|
| `pervehicle_cap` | Water-filling with the per-vehicle exponents beta_k, n_min <= n_k <= n_ref | Proposed (Figs. 2 to 6, Table 4) |
| `pervehicle` | The same without the upper limit n_ref | Table 3 ablation |
| `mean_exp` | n_min per vehicle; the rest split in proportion to w_k^(1/(1+beta)), beta = mean of beta_k | Proposed (Table 3) |
| `sqrt` | n_k proportional to w_k^(1/2) | Square-root rule |
| `proportional` | n_k proportional to w_k | Proportional |
| `uniform` | Equal split | Uniform |
| `dp` | Exact integer optimum by dynamic programming | DP optimum |

## Repository structure

```
README.md, CITATION.cff, LICENSE
run_all.m                  entry point (full or quick run, selected parts)
run_parallel.m             runs the experiments in background MATLAB sessions
src/                       simulation engine
  default_params.m           all parameters (Table 2 of the paper)
  pathloss_umi.m             TR 38.901 UMi-Street Canyon path loss
  link_budget.m              downlink SNR and rate
  sensing_snr.m              monostatic radar SNR, optional self-interference
  sensing_crlb.m             range and angle CRLB, optional multipath floor
  los_state.m                Markov line-of-sight (blockage) process
  road_network.m             TR 37.885 urban-grid mobility
  immekf_step.m              IMM-EKF with road-heading prior
  steady_beam_var.m          steady-state beam variance versus allocation
  build_beta_lut.m           fit of beta_k and c_k versus range
  lookup_beta_c.m            interpolation in the beta_k / c_k table
  allocate_policy.m          allocation rules
  handover_execute.m         interruption time and failure of a handover
  run_monte_carlo.m          system-level Monte Carlo simulation
  normcdf_local.m, write_csv.m
experiments/
  exp_main_results.m         Table 3, Figs. 2 to 5, beta_k versus range
  exp_sensitivity.m          Table 4, multipath floor, beta noise, Fig. 6
  gap_instance.m             5-vehicle instance of Table 3
plotting/make_figures.m    Figs. 2 to 6 from the CSV files
tests/smoke_test.m         installation check
results/reference/         results of the full run used in the paper
figures/reference/         figures of the paper (.eps and .png)
```

## Reproducibility

- Run s of every Monte Carlo point seeds both random number streams with 1000 + s, so all policies see the same traffic and blockage realisations. In MATLAB, the `rand('twister', s)` and `randn('state', s)` calls reproduce the reference results exactly.
- GNU Octave implements different random number generators. Its Monte Carlo results therefore agree with the reference results statistically, not digit for digit. The deterministic results (Table 3, the beta_k table and the allocation profile of Fig. 2) are identical.
- The estimation-noise analysis uses the fixed seed 2027.
- Table 3, the beta_k table and the allocation profile are deterministic and are checked by `smoke_test`.
- CSV files are written with 15 significant digits by `fprintf`, so the output does not depend on the MATLAB release.

## Citation

If you use this code, please cite the paper:

```bibtex
@article{Khan2026HandoverAwareISAC,
  author  = {Khan, Sajjad Ahmad},
  title   = {Handover-Aware Sensing Resource Allocation for Multi-Vehicle {ISAC}-Aided {6G} {V2X} Networks},
  journal = {Physical Communication},
  year    = {2026},
  pages   = {103520},
  doi     = {10.1016/j.phycom.2026.103520},
  url     = {https://doi.org/10.1016/j.phycom.2026.103520}
}
```

The volume number will be added when the article is assigned to an issue. Citation metadata is also provided in `CITATION.cff`, which GitHub shows under "Cite this repository".

## License

The code is released under the MIT License (see `LICENSE`). The paper itself is published by Elsevier and is not covered by this license.

## Contact

Sajjad Ahmad Khan, Department of Software Engineering, Faculty of Engineering, Kocaeli University, Türkiye.  
Email: sajjadahmad.khan@kocaeli.edu.tr  
ORCID: [0000-0002-0787-1357](https://orcid.org/0000-0002-0787-1357)
