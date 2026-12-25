# Photoacoustic axial resolution

Open PA_axial_resolution_derivation.docx for the equations, assumptions, simulations and experimental comparison. The study measures the width of a single target on a linear Hilbert envelope. Smaller FWHM indicates a narrower axial response.

## Quick start in MATLAB

Set the current directory to the folder containing this README.

```matlab
load('point_PA_signals.mat','S')
disp(S.results)
load(fullfile('wire_results','wire_results.mat'),'R')
disp(R.pairs(R.pairs.Group=="Usable",:))
plot_wire_PA
```

The included results and the two wire plots can be reviewed without the raw data. Running plot_wire_PA regenerates the two PNGs in wire_results. To calculate everything again, run

```matlab
S = point_PA_gaussian(25,8,1500);
[R,folder] = wire_PA_equalization;
```

The point calculation uses base MATLAB and overwrites the local point results. The wire calculation requires MATLAB, Signal Processing Toolbox and Curve Fitting Toolbox and writes a new folder in wire_runs. Both were tested in R2023a. No source data, filter or calibration files are edited.

## Point source

- point_PA_gaussian.m accepts center frequency and nominal single-lobe half-width at −3 dB in MHz, then sound speed in m/s. A 25 MHz center and 8 MHz half-width are illustrative assumptions. Frequencies are mirrored about zero.
- point_PA_signals.mat contains S. Columns in S.keys order correspond to flat, Gaussian, tapered flat, tapered Gaussian, full Gaussian, corrected Gaussian with hard limits and corrected Gaussian with tapered limits. The unbounded flat impulse derivative has no ordinary FWHM.
- S.H is the positive-frequency transfer function for each case. S.rf and S.env contain the calculated real pressure and analytic magnitude with the common source factor B set to 1. S.rfNorm and S.envNorm contain unit-peak versions used in the plots. Rows correspond to S.tau_ns and S.z_um. S.flat_exact and S.gaussian_exact are closed-form reference traces. S.relError records the relative errors against direct spectral integration.
- point_PA_widths.csv gives the time and axial FWHM. point_PA_comparison.png and point_PA_taper.png compare the receivers with matched frequency limits. point_PA_restoration.png uses the known Gaussian with λ = 0.005.
- The two numerical inverse examples use the same regularization formula. The wire calculation uses the measured PA spectral slope as an empirical model. The known Gaussian applies only in simulation.

## Wire inputs

The original recording is read in place. Its location is stored in the calibration settings.

```text
C:\Users\Admin\OneDrive - Washington University in St. Louis\experiment data\20231201Sitai\112221PAUS.bin
```

The default Repo is the parent Taylor_SAFT repository. The following files are read from it.

```text
SAFT_param_peak50.mat
PA_filter.mat
wire_phantom_linear\envelope_gain\20261224_172740_720\source_settings.mat
wire_phantom_linear\envelope_gain\20261224_172740_720\calibration.mat
wire_phantom_linear\envelope_gain\20261224_172740_720\paired_amplitudes.csv
```

For another local installation adjust both paths. The code verifies the original sample grid, Peak50 tables, filter and frame clipping flags.

```matlab
[R,folder] = wire_PA_equalization(Repo="D:\Taylor_SAFT", ...
    DataFile="D:\data\112221PAUS.bin",Frames=50:10:300,Plot=false);
plot_wire_PA(folder)
```

## Wire output files

The delivered wire_results folder corresponds to the MATLAB run 20261225_163219_758. Its two figures can be regenerated using R without loading the acquisition.

- wire_results.mat contains R. The original depth gate is R.valid and depths are R.z_mm in mm. R.fixedAxial is the linear compensated envelope indexed by depth sample, frame, method on the plain 5–20 MHz peak line. R.axial uses each reconstruction's own peak line. R.roi contains the wire patches. R.profile and R.gauss contain the lateral projection and fit. R.model stores the FFT window, spectral model and gain. R.kernel, R.gainCF and R.peak50 hold the final filters, depth correction and beamforming tables.
- wire_measurements.csv contains 156 rows covering all 26 frames and six methods. Plain, Window and Inverse specify no preprocessing, the 2–42 MHz taper and the tapered regularized inverse. The suffix 20 or 25 gives the upper edge of the 5 MHz to 20 or 25 MHz final FIR.
- FixedLine, FixedSample, FixedAxial_um and FixedEdge describe the shared lateral coordinate, selected depth, interpolated FWHM and edge flag. Use FixedAxial_um for the report. Axial_um refers to each method's own peak. Lateral_um is the width of a Gaussian fitted to the depth maximum at each lateral offset. UnderTwo flags fits narrower than two angular sample intervals. The pitch includes the 6.2 mm rotation radius.
- Clipped marks a digitizer limit in the 69-line by 121-sample window. Cropped indicates an incomplete ROI. Clean excludes both. SNR_dB and Contrast_dB use the peak and the standard deviation or mean of adjacent background envelopes. PSL_dB and ISLR_dB use the strongest sidelobe or the energy outside the main lobe within ±0.4 mm. Resolved indicates that both bounding minima exist. BoundaryPeak marks a sidelobe at the edge of the search.
- wire_paired.csv gives medians of within-frame changes, test minus baseline. Positive Reduction_pct means narrowing. Narrower counts improvements. Usable includes 11 frames. Shallow and Deep split the data at 15 mm. PSL_pairs counts resolved pairs and PSL_boundary counts those with a boundary peak. NunderTwo flags the number of pairs with limited lateral sampling.
- wire_widths.png shows the usable frames. wire_profiles.png displays frames 270 and 80. These single-wire results are exploratory. Profiles were normalized to each peak for display. No additional acquisition or patient data were used.
