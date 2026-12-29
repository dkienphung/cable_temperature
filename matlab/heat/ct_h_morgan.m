function [h, Nu, Ra] = ct_h_morgan(Ts, Ta, D, H)
%CT_H_MORGAN  h = Nu k/D, Morgan (1975), horizontal cylinder: Nu = C Ra^n (Incropera & DeWitt, Table 9.1).
if nargin < 4, H = 0; end
[~, Ra] = ct_h_churchill_chu(Ts, Ta, D, H);
Ra = max(Ra, 1e-10);
C = [0.675 1.02 0.850 0.480 0.125]; n = [0.058 0.148 0.188 0.250 0.333];
i = 1 + (Ra >= 1e-2) + (Ra >= 1e2) + (Ra >= 1e4) + (Ra >= 1e7);
Nu = reshape(C(i), size(Ra)) .* Ra.^reshape(n(i), size(Ra));
[~, k] = ct_air_props(0.5 * (Ts + Ta));
h = Nu .* k ./ D;
end
