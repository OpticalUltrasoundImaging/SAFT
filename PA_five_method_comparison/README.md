# Wire phantom comparison of two receive models and three controls

Open [the offline viewer](results/browse_wire.html) to inspect all 26 frames, choose 5–20 or 5–25 MHz, and change the dynamic range. The viewer contains display data. Use the MAT file for quantitative analyses.

## Main finding

The existing dB-slope inverse with Peak50-CF produced the smallest median axial FWHM at 5–25 MHz (97.47 µm). Peak50-CF alone gave 101.10 µm and the Gaussian inverse gave 127.23 µm. Relative to the slope model, the Gaussian increased axial width in 11 of 11 usable frames. Median paired changes were +29.75 µm in axial FWHM, +7.61 dB in SNR and +9.11 dB in contrast. Paired differences are computed frame by frame before taking the median. They can differ from differences between group medians.

All 26 frames from 50 to 300 in steps of 10 are saved. Fourteen have ADC clipping in the 69-line wire neighborhood and frame 50 has a cropped analysis ROI. The primary comparison uses frames 60 through 120 in steps of ten, 260, 270, 290 and 300. These sample depths of 6.95–9.45 mm and 16.55–19.45 mm, leaving a gap around the 15 mm focus. The lateral fits marked UnderTwo span fewer than two A-line spacings and have limited sampling. This is a comparison on the same wire scan used in calibration.

## MATLAB

Use MATLAB R2023a with Signal Processing Toolbox and Curve Fitting Toolbox. Start in the folder containing this README.

```matlab
% Examine the delivered results without accessing the raw recording.
load(fullfile('results','wire_results.mat'),'R')
disp(R.summary)
disp(R.pairs)
plot_wire_PA_five    % redraw figures and viewer in results

% Rerun the analysis in a new timestamped folder under runs.
[R,out] = run_wire_PA_five;
% Replot that run later with plot_wire_PA_five(out).

% Optional example that also saves full native arrays for two frames.
[R2,out2] = run_wire_PA_five(Frames=[80 270],SaveFull=true);
```

The original recording is `C:\Users\Admin\OneDrive - Washington University in St. Louis\experiment data\20231201Sitai\112221PAUS.bin`. The default Repo is the parent Taylor_SAFT project. To use another location specify the Repo and DataFile name-value arguments. The script reads SAFT_param.mat, SAFT_param_peak50.mat and PA_filter.mat from Repo. It also uses source_settings.mat, paired_amplitudes.csv and calibration.mat in `wire_phantom_linear/envelope_gain/20261224_172740_720`. Keep the original parameter sets for reproduction. Their consistency is checked at run time.

## Methods

Each passband uses the same five branches, in order. These are conventional, geometric SAFT-CF without a delay multiplier, Peak50 SAFT-CF, slope inverse plus Peak50 SAFT-CF, and Gaussian inverse plus Peak50 SAFT-CF. The final FIR has order 260 in each case. The conventional and geometric branches use their corresponding saved envelope gains. All three Peak50 branches share the same Peak50 gain.

Both inverses act on each RF A-line before beamforming with a real, even gain G = W H / (H^2 + Lambda), an 8192-point FFT and Lambda = 0.005. Let u be absolute frequency in MHz. W rises from 0 to 1 as a squared sine over 2–5 MHz, stays at 1 through 36 MHz, and falls as a squared cosine to 0 at 42 MHz. Outside 2–42 MHz it is zero.

* Slope H = 10^(-0.75 (u - 2) / 20) over the analysis band.
* Gaussian H is the sum of lobes centered at ±25 MHz, scaled to unity at 25 MHz. The nominal single-lobe −3 dB half-width of 8 MHz gives sigma = 9.62546 MHz. This is a candidate one-way model inferred from pulse-echo bandwidth. Neither model is a direct one-way calibration. CenterMHz, HalfWidthMHz and Lambda are editable arguments.

FWHM is calculated on the depth-compensated linear Hilbert envelope, before log compression. FixedAxial_um uses the same A-line for all ten reconstructions of each frame, selected at the 5–20 MHz Peak50-CF maximum. The code searches for each method's own depth peak in the wire ROI and interpolates the nearest half-amplitude crossings. Axial_um instead uses each method's own peak A-line. Lateral_um uses a single Gaussian fit to the depth maximum at each A-line in the ROI, with arc spacing computed from depth plus rotation radius. SNR and contrast use 20 log10 of peak divided by adjacent background standard deviation and mean, respectively.

## Saved files

* [Summary](results/summary.csv), [frame-level measurements](results/wire_measurements.csv), [paired comparisons](results/wire_paired.csv) and [frequency response](results/frequency_response.csv) are CSV files.
* [Model and inverse gain](results/frequency_models.png), images, normalized profiles and depth plots are PNG files. The prefix all_depth includes the flagged frames. Static images use a shared 50 dB scale per frame and the same 2.7 × 2.7 mm window centered on the reference Peak50-CF peak.
* [wire_results.mat](results/wire_results.mat) stores the R structure. R.methods lists columns 1–5 for 5–20 MHz and 6–10 for 5–25 MHz. R.image holds linear envelope crops of 65 lines × 361 samples × 26 frames × 10 columns centered on the saved ROI centers. R.imageOffsets and R.imageDepth give relative line and sample indices. R.roi holds the smaller analysis crops. R.fixedAxial gives the full valid-depth profiles on the common A-line. R.profile and R.gauss hold lateral profiles and fitted curves. R.model stores both spectral responses and inverse gains.
* SaveFull defaults to false for the supplied run. Set it to true to additionally save each frame's full signedRF before the final FIR and env after Hilbert detection and depth compensation, for all A-lines at valid depths.
