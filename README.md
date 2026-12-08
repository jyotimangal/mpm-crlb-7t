# MPM CRLB optimisation at 7 T

MATLAB code for exploring flip-angle and readout settings for multi-echo gradient-echo (GRE) acquisitions using a Cramér–Rao lower bound (CRLB) model. The optimisation evaluates parameter-estimation efficiency across tissue models and B1+ values, and the main script also produces plots and compares selected protocol settings.

This is research code rather than a packaged MATLAB toolbox. The scripts reflect the workflow used in the study; some inputs and helper functions are local to the original analysis environment and are not included here.

## What is in the repository

- `mainCode.m` — top-level analysis and plotting workflow, including the TR/bandwidth search.
- `calculatePreCostFunction.m`, `calculateParforTissues.m` — prepare and run the optimisation for the selected tissue parameters.
- `newCostFunctionInvivo.m`, `mult_pinv.m` — build the Fisher information matrix and calculate the CRLB-based cost.
- `ReturnTissueValues.m` — example tissue parameter grids for in-vivo, uniform-B1, phantom, and potassium-muscle models.
- `makeTEarray.m` — derive echo times from bandwidth, TR, resolution, and RF pulse selection.
- `calculateOptimMatrix.m`, `find_max_efficiencies.m`, `plotMapsAndEfficiency.m`, `lineplot_efficiency.m`, `selectPlotParams.m` — select and visualise protocol settings and efficiencies.
- `covToEfficiency.m`, `EfficiencyToCoV.m` — convert between coefficient of variation and efficiency.

## Requirements and local inputs

The current scripts expect a MATLAB installation with the Optimization Toolbox (`fmincon`). They also use `brewermap` for plot colours and depend on signal-model and gradient-timing fit files that are not tracked in this repository. In particular:

- `SPGR_signal_handles.mat` provides the signal and derivative function handles used by the cost function.
- `FirstTEFromBWfit.mat`, `FirstTEFromBWfit_ss.mat`, and `TRminusLastTEfromBWfit_ss.mat` are loaded by `makeTEarray.m`.
- `setDefaults`, `plotMapsAndEfficiency`, `lineplot_efficiency_TEs`, and any other local helpers not present in this repository must be available on the MATLAB path.

`calculatePreCostFunction.m` currently loads the signal handles from `C:/PhantomValidation/SPGR_signal_handles.mat`. Update that path for your environment and place the fit files somewhere MATLAB can find them before running. The fit files and signal model are not included, so the repository alone is not a self-contained reproduction environment.

## Running

1. Clone the repository and add its directory (and the required local dependencies above) to the MATLAB path.
2. Open `mainCode.m` and review the model, tissue selection, TR and bandwidth grids, noise assumptions, and RF pulse setting near the top of the script.
3. Set `initpoints` to the number of optimisation initialisations you want to try. The optimisation can take a while, especially over a large grid.
4. The script contains a `keyboard` statement before starting the calculation. Remove or comment it out for unattended runs; otherwise MATLAB will pause there for interactive input.
5. Run `mainCode` from MATLAB and inspect the generated figures and printed protocol summaries.

The checked-in defaults are an example analysis configuration, not a universal protocol recommendation. Confirm units, tissue values, noise inputs, and local sequence constraints for your own experiment before interpreting results.

## Notes on reproducibility

This repository does not currently include input datasets, fitted timing functions, a MATLAB project file, automated tests, or a pinned MATLAB/toolbox version. The optimisation uses random initial points, so results can vary between runs unless the random number generator is seeded. Record the MATLAB version, dependency versions, local input files, and parameter settings alongside any results you report.

## Citation and use

If you use this code in a publication, please cite the associated work once its bibliographic details are available and describe any modifications made for your analysis. No license file is currently included; please contact the repository owner if you need permission for reuse beyond what GitHub's default terms allow.
