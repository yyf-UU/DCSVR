# DCSVR

MATLAB implementation of DCSVR for tracking motor unit discharge timings across recording days using a reference-day discharge-rate constraint and iterative separation-vector reconstruction.

## Files

- `DCSVR_Process.m`: main tracking algorithm, including its dynamic-programming (DP) subfunctions.
- `make_day1_rate_band_v2.m`: constructs and optionally plots the discharge-rate constraint band.
- `Recruit_Threshold.m`: estimates recruitment threshold and timing for force-based alignment.
- `example_DCSVR.m`: reproducible experimental single-motor-unit demonstration.
- `Common_MU_example.mat`: one real reference and target MU from Day 2, together with its preprocessed target-region sEMG, synchronized force trajectories and MVC values.
- `Results_example.mat`: corresponding original DCSVR result from the stored Day 2 results.
- `helpers/`: eleven MATLAB helper functions required by DCSVR, including signal extension, initialization, spike extraction, quality metrics, and evaluation.

## Installation and dependencies

Use MATLAB R2022b or newer with Signal Processing Toolbox and Statistics and Machine Learning Toolbox. All required MATLAB helper files are included in `helpers/`; no separate gCKC installation is needed to run this example. The example automatically adds the helper directory to the MATLAB path. For direct use of `DCSVR_Process`, add the repository and its `helpers/` directory to the MATLAB path.

Bundled helper functions: `extend`, `directdecomp`, `CoVISI`, `RoA`, `spiketrain2cell`, `spikeExtraction`, `remRepeatedInd`, `pnr`, `sil`, `labelTP_byRoA`, and `pulseAcc`. The last two functions are used only for evaluation against an offline reference. These are the original compatible laboratory implementations; no algorithmic changes were made to the helpers. Author attribution is retained, and personal contact information is omitted from the release copies.

The official laboratory gCKC repository URL and permission to redistribute the bundled helpers must be confirmed before release. The full gCKC algorithm is not included.

## Example

Run `example_DCSVR` from the repository directory in MATLAB. The example loads one real experimental MU extracted from the corresponding Day 2 common-MU and results files. Target-day sEMG was preprocessed using the original Day 1 decoder parameters; no simulated data are used. The script runs DCSVR, checks the recovered pulse indices against the stored result, verifies tracking with and without a target offline reference, and displays the discharge-rate constraint band. The single selected example is intended to demonstrate reproduction, not to establish population-level performance. Subject identifiers and unrelated recordings and results have been excluded.

## Inputs

```matlab
Results = DCSVR_Process(day1MU, daynMU, pre_dayn_data_sEMG, ...
    day1_force, day1_MVC, dayn_force, dayn_MVC, ...
    exFactor, lambda_boot, Dischargetolerance);
```

The recommended calling pattern is one motor unit at a time, matching the original tracking script.

| Input | Description |
| --- | --- |
| `day1MU.Ctx` | Reference-day cross-correlation vector, one column per MU; length equals channels × `exFactor`. |
| `day1MU.MUPulses` | Cell array containing reference-day discharge sample indices (one-based, sorted, preferably row vectors). |
| `daynMU.MUPulsesonline` | Target-day online initial discharge estimate, a vector of sample indices for the MU. |
| `daynMU.PNRonline` | Pulse-to-noise ratio (dB) of the online estimate. |
| `daynMU.Covonline` | Coefficient of variation of interspike intervals (dimensionless), calculated using `CoVISI`. Case-sensitive field name. |
| `daynMU.MUPulses` | **Optional, evaluation only**: cell containing the target-day offline reference discharge indices. It is never used to initialize or reconstruct the separation vector or build the rate constraint. |
| `pre_dayn_data_sEMG` | Preprocessed target-day sEMG, channels × samples, sampled at 2048 Hz. Channel order and preprocessing must match the reference-day template. |
| `day1_force`, `dayn_force` | Synchronized force trajectories sampled at 200 Hz, expressed as fractions of MVC, not percentages (e.g., 0.2 = 20% MVC). |
| `day1_MVC`, `dayn_MVC` | Positive maximum voluntary contraction values in the same physical force unit. |
| `exFactor` | Signal extension factor; original setting: 10. |
| `lambda_boot` | Regularization coefficient: `0.8*trace(Cxx_day2)/size(Cxx_day2,1)`, with `Cxx_day2` computed from the aligned extended target signal as in the example. |
| `Dischargetolerance` | Relative discharge-rate tolerance; original example: 0.2. |

The original code assumes 2048 Hz sEMG, 200 Hz force, and a 30-second trial. Resampling and reference/target synchronization must be performed before calling the algorithm. The reference MUST must contain enough valid interspike intervals to construct the discharge-rate band.

## Outputs

`Results` is a structure array with one entry per reference-day MU:

- `day1pulse`, `daynpulses`, `refPulses`: reference-day, estimated target-day, and optional offline target-day reference discharge sample indices, respectively.
- `PNRs`: pulse-to-noise ratio (dB); `SILs`: reserved field (not populated by the original implementation).
- `k`, `converged`, `runtime`: iteration count, convergence flag, and elapsed reconstruction time (seconds).
- `TP_ratio`, `RoA`, `F1`: evaluation metrics, returned as fractions (not percentages); remain `NaN` when no offline reference is supplied.

To plot the discharge-rate constraint independently, call:

```matlab
Band = make_day1_rate_band_v2(day1MU.MUPulses{1}, ...
    day1_force, day1_MVC, dayn_force, dayn_MVC, 0.2, [0 30], 1);
```

`Band.spike_time` is the sample-coordinate axis; `Band.y_lowRate`, `Band.y_highRate`, and `Band.y_refRate` are rates in Hz. The final argument controls plotting (1 = draw; 0 = no plot).

## Implementation and citation

The original DCSVR reconstruction and DP routines are retained. The release copy of the main function adds an optional-reference check and skips evaluation when the target offline MUST is absent or empty. Tracking itself is unchanged. The experimental example was tested with MATLAB R2022b after restoring the default MATLAB path, using only the bundled helper functions and installed MATLAB toolboxes. The recovered 199 discharge indices exactly matched the stored DCSVR result.

If you use this implementation, please cite the associated DCSVR paper. Full manuscript citation (authors, title, venue, year and DOI) should be inserted here by the authors before publication.

## License

No license is assigned in this release draft. The code authors must confirm redistribution permission, the repository license, and any external dependency licensing before making the repository public. The example includes a limited subset of real participant-derived recordings; public redistribution requires confirmation of the relevant ethics/consent and institutional data-sharing permissions. Removing identifiers alone does not establish that permission.
