function output = PA_reconstruction(PA, n, f, m, db)
kernel = fir2(n, f, m);
rf_raw = PA;
rf_filt = conv(rf_raw, kernel,'same');
rf_env = abs(hilbert(rf_filt));
rf_log = log_compress(rf_env, db);
output = rf_log;
end