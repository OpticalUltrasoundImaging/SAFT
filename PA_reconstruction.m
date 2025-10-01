function output = PA_reconstruction(PA, filter)
kernel = fir2(filter.n, filter.f, filter.m);
rf_raw = PA;
rf_filt = conv(rf_raw, kernel,'same');
rf_env = abs(hilbert(rf_filt));
rf_log = log_compress(rf_env, filter.db);
output = rf_log;
end