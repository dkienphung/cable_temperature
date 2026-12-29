function [ep, X, Y] = ct_iec60949_factor(t, S_mm2, sigma_c, sigma_i, rho_i, F)
%CT_IEC60949_FACTOR  Non-adiabatic factor of IEC 60949 for a conductor, I = ep * I_adiabatic.
%   ep = ct_iec60949_factor(t, S)       copper with XLPE insulation, X = 0.41, Y = 0.12
%   [ep, X, Y] = ct_iec60949_factor(t, S, sigma_c, sigma_i, rho_i, F)    general formula
%   ep = sqrt(1 + X sqrt(t/S) + Y t/S),  X = F C1/sigma_c sqrt(sigma_i/rho_i),
%   Y = F^2 C2/sigma_c sigma_i/rho_i,  C1 = 2464 mm/m, C2 = 1.22 K m mm2/J, F = 0.7 (imperfect contact).
if nargin < 3
    X = 0.41; Y = 0.12;
else
    if nargin < 6 || isempty(F), F = 0.7; end
    X = F * 2464 / sigma_c * sqrt(sigma_i / rho_i);
    Y = F^2 * 1.22 / sigma_c * sigma_i / rho_i;
end
ep = sqrt(1 + X * sqrt(t / S_mm2) + Y * t / S_mm2);
end
