function output = log_compress(rf_env, db)
x = 20 * log10(rf_env) + db;
x(x < 0) = 0;
output = x;
end