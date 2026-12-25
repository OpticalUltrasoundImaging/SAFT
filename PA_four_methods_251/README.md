# Four PA reconstructions of a single wire at 5–25 MHz

[Browse all 251 frames](results/browse_wire.html) locally in a browser. The depth scatter and frame controls select the same wire location in the four images. The 8-bit, 84 dB display copies are for viewing. The MAT file preserves linear amplitudes.

## What to compare

[All measurements versus depth](results/all_depth_5_25MHz.png) includes 251 frames with 1,004 reconstructions. [Unclipped measurements](results/depth_5_25MHz.png) includes 117 frames. [Paired changes](results/paired_by_depth.png) compares adding the empirical inverse to Peak50-CF. The dots represent individual measurements. Lines join medians from adjacent 0.5 mm bins with no smoothing or interpolation over missing bins. [Reconstructed images](results/images_5_25MHz.png) and [profiles](results/profiles_5_25MHz.png) show frames 270 and 80 at two depths.

We used every integer frame from 50 through 300. A frame is flagged if any raw sample in the 69 A-lines by 121 samples around the wire reaches an ADC limit. There were 133 such frames. Frame 50 has an incomplete wire ROI. The main analysis keeps 40 frames at 6.89–9.91 mm and 77 at 16.11–19.89 mm. The entire 14–16 mm region contains clipped central RF. Results there are descriptive only. Repeated depths and neighboring frames are not independent data sets. The same scan supplied the calibration and the pilot comparisons.

## Four matched methods

1. **Conventional** uses the central RF line.
2. **Geometric SAFT-CF** uses the saved geometric aperture and one-way delays with no delay multiplier.
3. **Peak50-CF** uses the calibrated Peak50 aperture and delays.
4. **Inverse + Peak50-CF** uses the same Peak50 settings and first multiplies each RF A-line spectrum by the regularized inverse.

For the inverse, u is absolute frequency in MHz. H = 10^[-0.75(u − 2)/20] on 2–42 MHz. The real, even multiplier G = W H / (H² + 0.005) is zero outside that interval. W rises as a squared sine over 2–5 MHz, equals one over 5–36 MHz, and falls as a squared cosine over 36–42 MHz. This is a fixed empirical PA weighting. It cannot identify the one-way transducer response from a measured PA spectrum. The one-dimensional FFT length is 8,192 at 180 MHz. The inverse applies before the delays and nonlinear coherence factor.

The final order-260 fir2 bandpass is 5–25 MHz for every method. The code constructs it locally and leaves PA_filter.mat unchanged. Each branch uses Hilbert detection and the saved depth gain appropriate to its beamformer. Both Peak50 branches use identical gains. No Gaussian spectral response is evaluated in this run. The lateral width still uses the established Gaussian fit.

## Measurements

* FixedAxial_um is the primary axial FWHM. It uses the plain 5–25 MHz Peak50-CF peak A-line for all four methods in each frame. Interpolate the nearest crossings at half of each method's local peak on the linear, depth-compensated Hilbert envelope, then multiply by the one-way spacing of 8.333 µm per sample. Axial_um uses each method's own peak A-line as a sensitivity check.
* Lateral_um uses the maximum over the depth ROI at each A-line and a single Gaussian fit. Arc spacing is (depth + 6.2 mm) × 2π/1000. The UnderTwo flag identifies fitted widths below two A-line intervals. Sampled in the paired table retains usable frames where both widths span at least two intervals. This restriction changes the mix of depths.
* SNR_dB and Contrast_dB are 20 log10 of each method's peak divided by the standard deviation or mean of the adjacent linear background, respectively. Background windows are 60–90 A-lines on both sides and ±36 samples about the recorded depth. The image display range has no effect on these measurements.
* Differences use matching frame IDs. A negative width change means a narrower profile. A positive dB change means a higher value. A median paired change can differ from the difference between the separate method medians.

## MATLAB

Run in this folder with MATLAB R2023a. Rebuilding from the recording requires Signal Processing Toolbox and Curve Fitting Toolbox.

```matlab
load(fullfile('results','wire_results.mat'),'R')
disp(R.summary)
disp(R.pairs)
plot_wire_PA_four                    % redraw from the packaged results
[R,out] = run_wire_PA_four;          % fresh timestamped run
plot_wire_PA_four(out)               % redraw a new run
```

The raw file is `C:\Users\Admin\OneDrive - Washington University in St. Louis\experiment data\20231201Sitai\112221PAUS.bin`. The default Repo is Taylor_SAFT. The script reads SAFT_param.mat, SAFT_param_peak50.mat and the calibration files source_settings.mat, paired_amplitudes.csv and calibration.mat from wire_phantom_linear/envelope_gain/20261224_172740_720. Repo and DataFile accept alternative locations. The packaged run used Plot=false and then plot_wire_PA_four(out) separately. A default rerun does both operations.

* [All measurements](results/wire_measurements.csv), [summary](results/summary.csv), [paired changes for the six method pairs](results/wire_paired.csv), [frame differences](results/inverse_vs_Peak50.csv), [bin medians](results/depth_bins.csv) and [spectral weights](results/frequency_response.csv) are CSV files. All and Usable in the summary refer to the complete and screened sets. Shallow and Deep use only screened frames.
* [MATLAB arrays](results/wire_results.mat) include R.image (65 lines × 361 samples × 251 frames × 4 methods), R.roi, R.fixedAxial, R.axial, R.profile, R.gauss, R.model, R.kernel, R.gain and R.measurements. Crops retain the original wire center with missing samples stored as NaN. R.methods records the order. By default, full native RF and envelope volumes are not saved. Use SaveFull=true for additional per-frame files if needed.
* The results/pilot folder contains two historical summaries supporting the choices discussed in the Word derivation. The separate upper-cutoff sweep used the 5–20 MHz **inverse** peak line. The earlier response-model comparison used the 5–20 MHz **plain** Peak50-CF peak line. Those two reference lines differed by one interval on frame 300 in the screened subset. The new 5–25 MHz plain anchor agrees with the model comparison in all 26 overlapping frames.
