function FWHM = FWHM_calc(ROI, z0, da)
Ir = max(ROI, [], 2);

x  = (1:numel(Ir))';              % x-coordinates (1..101); replace with real x if you have it
y  = Ir(:);                       % ensure column
[yfit, gof] = fit(x, y, 'gauss1');% y = a1*exp(-((x-b1)^2)/(2*c1^2))

% A     = yfit.a1;                  % amplitude
% mu    = yfit.b1;                  % mean
sigma = yfit.c1;                  % std dev

FWHM = 2*sqrt(log(2))*sigma*da*z0;  