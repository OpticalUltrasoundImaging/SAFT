function [SNR_dB, Contrast_dB, SNR_lin, Contrast_lin, info] = PA_snr_contrast(PA, idx, dB_thre, idx_start)
% PA_SNR_CONTRAST  Compute SNR and Contrast around a PA peak using a dB threshold.
%
% Inputs
%   PA         : 1xN (or Nx1) vector, PA amplitude trace (use envelope if possible)
%   idx        : index of the peak (1-based)
%   dB_thre    : drop threshold in dB (e.g., 20)
%   idx_start  : start index for the left-side background segment
%
% Outputs
%   SNR_dB, Contrast_dB : results in dB (amplitude ratios -> 20*log10)
%   SNR_lin, Contrast_lin : linear ratios
%   info : struct with useful details (peak, thr, bg_mean/std, indices)

    arguments
        PA (:,1) double
        idx (1,1) double {mustBeInteger, mustBePositive}
        dB_thre (1,1) double {mustBeNonnegative}
        idx_start (1,1) double {mustBeInteger, mustBePositive}
    end

    % Ensure column vector
    PA = PA(:);
    N  = numel(PA);

    % Clamp indices to valid range
    idx       = max(1, min(N, idx));
    idx_start = max(1, min(N, idx_start));

    % Peak and threshold (amplitude)
    peak = PA(idx);
    thr  = peak * 10^(-dB_thre/20);

    % Find last index < thr to the LEFT of peak
    left_idx_below = find(PA(1:idx) < thr, 1, 'last');
    if isempty(left_idx_below), left_idx_below = 1; end

    % Find first index < thr to the RIGHT of peak
    tmp = find(PA(idx:end) < thr, 1, 'first');
    if isempty(tmp)
        right_idx_below = N;
    else
        right_idx_below = idx - 1 + tmp;
    end

    % Build background from [idx_start : left_idx_below] and [right_idx_below : end]
    % (empty pieces are fine and will be ignored)
    left_seg  = [];
    if left_idx_below >= idx_start
        left_seg = PA(idx_start:left_idx_below);
    end
    right_seg = [];
    if right_idx_below <= N
        right_seg = PA(right_idx_below:end);
    end
    PA_bg = [left_seg; right_seg];

    % Fallback if background is empty (edge case)
    if isempty(PA_bg)
        % Use a small pre-peak window if available; else mark as NaN
        pre_end = max(1, idx-10);
        PA_bg = PA(1:pre_end);
        if isempty(PA_bg)
            SNR_lin = NaN; Contrast_lin = NaN;
            SNR_dB = NaN;  Contrast_dB  = NaN;
            info = struct('peak',peak,'thr',thr, ...
                'left_idx_below',left_idx_below,'right_idx_below',right_idx_below, ...
                'bg_mean',NaN,'bg_std',NaN,'PA_bg_len',0);
            return
        end
    end

    % Background stats
    bg_mean = mean(PA_bg);
    bg_std  = std(PA_bg);

    % Linear ratios (use eps guards)
    SNR_lin      = peak / max(bg_std, eps);
    Contrast_lin = peak / max(bg_mean, eps);

    % Convert to dB (amplitude ratios)
    SNR_dB      = 20*log10(SNR_lin);
    Contrast_D_B = 20*log10(Contrast_lin); %#ok<NASGU>  % (kept for clarity)

    % Return with the expected variable name
    Contrast_dB = 20*log10(Contrast_lin);

    % Info struct
    info = struct( ...
        'peak', peak, ...
        'thr', thr, ...
        'left_idx_below', left_idx_below, ...
        'right_idx_below', right_idx_below, ...
        'bg_mean', bg_mean, ...
        'bg_std', bg_std, ...
        'PA_bg_len', numel(PA_bg) ...
    );
end
