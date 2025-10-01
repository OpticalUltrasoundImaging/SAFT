function [PA, PA_saft, PA_saft_cf, PA_filt_raw, PA_filt_saft, PA_filt_saft_cf] = ...
    PA_saft_pipeline(PA, SAFT_param, filter, normalization)
% PA_SAFT_PIPELINE
%   Run SAFT(+CF) and bandpass/beamforming reconstruction on a PA frame.
%
% Inputs
%   PA            : [N_ascan x Nz] PA data (rows=A-scans, cols=depth)
%   SAFT_param    : struct with fields required by PA_SAFT and normalization:
%                   .Nsz, .Nez (depth index range), and (optional)
%                   .norm_raw, .norm_saft, .norm_saftcf (vectors of length Nez-Nsz)
%   filter        : user-defined filter settings passed to PA_reconstruction
%   normalization : 1 to apply per-depth normalization, 0 to skip
%
% Outputs
%   PA, PA_saft, PA_saft_cf          : raw, SAFT, SAFT+CF images (A-scan x depth)
%   PA_filt_raw, PA_filt_saft, PA_filt_saft_cf : filtered versions

[PA, PA_saft, PA_saft_cf] = PA_SAFT(PA, SAFT_param);

%% Image reconstruction
% SAFT
PA_filt_raw = zeros(size(PA));
PA_filt_saft = zeros(size(PA));
PA_filt_saft_cf = zeros(size(PA));

for i = 1:size(PA, 1)
    PA_filt_raw(i,:) = PA_reconstruction(PA(i,:), filter);
    PA_filt_saft(i,:) = PA_reconstruction(PA_saft(i,:), filter);
    PA_filt_saft_cf(i,:) = PA_reconstruction(PA_saft_cf(i,:), filter);
end
if normalization == 1
    for iz = (SAFT_param.Nsz+1):SAFT_param.Nez
        PA_filt_raw(:,iz) = PA_filt_raw(:,iz) / SAFT_param.norm_raw(iz-SAFT_param.Nsz);
        PA_filt_saft(:,iz) = PA_filt_saft(:,iz) / SAFT_param.norm_saft(iz-SAFT_param.Nsz);
        PA_filt_saft_cf(:,iz) = PA_filt_saft_cf(:,iz) / SAFT_param.norm_saftcf(iz-SAFT_param.Nsz);
    end
end
end
