# Rank Deficient: Error-Aware MIMO-NOMA under Imperfect CSI

## Requirements
- MATLAB.
- CVX Version 2.2 (installed and set up with `cvx_setup`). Solvers: SDPT3 / SeDuMi, bundled with CVX.

## How to run
1. Open MATLAB in this folder and run `cvx_setup` once.
2. Settings are in `figParams.m` "except for run_cairo_campus_final_2maps.m; It uses its own parameters" (drops `num_mc`, PSO `G`/`D`, seed `base_seed`).
3. Run one script (all helper functions must stay in the same folder):

| Script                      | Produces                              |
|-----------------------------|---------------------------------------|
| Sca_Iterations.m            | Fig. 1  sum rate vs SCA iteration     |
| CompareSNR.m                | Fig. 2  sum rate vs SNR               |
| AvgSumRateVsCSI.m           | Fig. 3  sum rate vs CSI error         |
| heatmapSumRateGain.m        | Fig. 4  gain heat map (SNR x CSI error)|
| run_cairo_campus_final_2maps.m |            campus maps             |

Reported results used 10 Monte Carlo drops.

## Notes
- `P.solver` must stay 'cvx': the fmincon alternative (powerAllocSCA_fmincon.m) is not included.
