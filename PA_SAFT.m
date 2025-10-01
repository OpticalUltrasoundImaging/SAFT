function [PA, PA_saft, PA_saft_cf] = PA_SAFT(PA, SAFT_param, normalization)
% PA SAFT function for AR-PAM A-lines
% A-scan number each roration
N_ascan = size(PA, 1);
% PA data after SAFT
PA_saft = PA;
% Normalization Factor of SAFT
NF_saft = ones(size(PA));
% CF denominator
CF_denom = abs(PA).^2;
% PA = abs(hilbert(PA));
for iz = (SAFT_param.Nsz+1):min(SAFT_param.Nez,size(PA,2))
    for i_ascan = 1:N_ascan
        for di_saft = 1:(SAFT_param.N_saft(iz-SAFT_param.Nsz,1)-1)
            i_saft = i_ascan - di_saft;
            if i_saft > 0
                PA_saft(i_saft, iz) = PA_saft(i_saft, iz) + PA(i_ascan, max(1,round(iz+SAFT_param.time_delay(iz-SAFT_param.Nsz,di_saft))));
                CF_denom(i_saft, iz) = CF_denom(i_saft, iz) + abs(PA(i_ascan, max(1,round(iz+SAFT_param.time_delay(iz-SAFT_param.Nsz,di_saft)))))^2;
                NF_saft(i_saft, iz) = NF_saft(i_saft, iz) + 1;
            else
                i_saft = N_ascan + i_saft;
                PA_saft(i_saft, iz) = PA_saft(i_saft, iz) + PA(i_ascan, max(1,round(iz+SAFT_param.time_delay(iz-SAFT_param.Nsz,di_saft))));
                CF_denom(i_saft, iz) = CF_denom(i_saft, iz) + abs(PA(i_ascan, max(1,round(iz+SAFT_param.time_delay(iz-SAFT_param.Nsz,di_saft)))))^2;
                NF_saft(i_saft, iz) = NF_saft(i_saft, iz) + 1;
            end
            i_saft = i_ascan + di_saft;
            if i_saft <= N_ascan
                PA_saft(i_saft, iz) = PA_saft(i_saft, iz) + PA(i_ascan, max(1,round(iz+SAFT_param.time_delay(iz-SAFT_param.Nsz,di_saft))));
                CF_denom(i_saft, iz) = CF_denom(i_saft, iz) + abs(PA(i_ascan, max(1,round(iz+SAFT_param.time_delay(iz-SAFT_param.Nsz,di_saft)))))^2;
                NF_saft(i_saft, iz) = NF_saft(i_saft, iz) + 1;
            else
                i_saft =  i_saft - N_ascan;
                PA_saft(i_saft, iz) = PA_saft(i_saft, iz) + PA(i_ascan, max(1,round(iz+SAFT_param.time_delay(iz-SAFT_param.Nsz,di_saft))));
                CF_denom(i_saft, iz) = CF_denom(i_saft, iz) + abs(PA(i_ascan, max(1,round(iz+SAFT_param.time_delay(iz-SAFT_param.Nsz,di_saft)))))^2;
                NF_saft(i_saft, iz) = NF_saft(i_saft, iz) + 1;
            end
        end
    end
end
% CF demonator = sum(abs(RF)^2) * N
CF_denom = CF_denom .* NF_saft;
% CF numerator
CF_numer = abs(PA_saft) .^2;
% CF calculation
CF = CF_numer ./ CF_denom;

PA_saft = PA_saft ./ NF_saft;
PA_saft_cf = PA_saft .* CF;
% Replace NaN values with 0
PA_saft_cf(isnan(PA_saft_cf)) = 0;

if normalization == 1
    for iz = (SAFT_param.Nsz+1):SAFT_param.Nez
        % PA(:,iz) = PA(:,iz) / SAFT_param.amp_norm(iz-SAFT_param.Nsz);
        % PA_saft(:,iz) = PA_saft(:,iz) / SAFT_param.amp_norm(iz-SAFT_param.Nsz);
        % PA_saft_cf(:,iz) = PA_saft_cf(:,iz) / SAFT_param.amp_norm(iz-SAFT_param.Nsz);
        PA(:,iz) = PA(:,iz) / SAFT_param.norm_saft_cf(iz-SAFT_param.Nsz);
        PA_saft(:,iz) = PA_saft(:,iz) / SAFT_param.norm_saft_cf(iz-SAFT_param.Nsz);
        PA_saft_cf(:,iz) = PA_saft_cf(:,iz) / SAFT_param.norm_saft_cf(iz-SAFT_param.Nsz);
    end
end

% Normalization of PA, PA_saft and PA_saft_cf, for image sreconstruction
PA = PA / max(abs(PA(:)));
PA_saft = PA_saft / max(abs(PA_saft(:)));
PA_saft_cf = PA_saft_cf / max(abs(PA_saft_cf(:)));
% Get rid of data before starting point and after end point
PA(:,1:SAFT_param.Nsz) = 0;
PA_saft(:,1:SAFT_param.Nsz) = 0;
PA_saft_cf(:,1:SAFT_param.Nsz) = 0;
if (SAFT_param.Nez < size(PA,2))
    PA(:,SAFT_param.Nez:end) = 0;
    PA_saft(:,SAFT_param.Nez:end) = 0;
    PA_saft_cf(:,SAFT_param.Nez:end) = 0;
end