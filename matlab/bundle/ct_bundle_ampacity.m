function s = ct_bundle_ampacity(b, Tmax, ratio, Ta, tol)
%CT_BUNDLE_AMPACITY  Largest currents ratio x factor for which no conductor exceeds Tmax (scalar or one per wire;
%   [] = rating of each wire).  ratio: relative current of each wire (scalar = equal, 0 = wire without current).
if nargin < 2 || isempty(Tmax), Tmax = cellfun(@(c) c.max_continuous_temperature, b.cables); end
if nargin < 3 || isempty(ratio), ratio = 1; end
if nargin < 4 || isempty(Ta), Ta = b.cables{1}.ambient_temperature; end
if nargin < 5, tol = 1e-8; end
p = ct_bundle_currents(b, ratio); lim = ct_bundle_currents(b, Tmax);
if any(lim <= Ta)
    error('ct_ampacity:Tmax', 'T_max = %g degC must be above the ambient temperature of %g degC: no current is permissible', min(lim), Ta);
end
if ~any(p), error('ct_bundle:ratio', 'ratio: at least one wire must carry current'); end
T = 0.5 * (Ta + min(lim)) * ones(b.N, 1);
for it = 1:200
    [K, rhs] = ct_bundle_system(b, T, Ta);
    q = zeros(b.N, 1); q(b.base) = p.^2 .* (b.r0 + b.r1 .* T(b.base));
    X = K \ [rhs, q];
    x2 = min((lim - X(b.base, 1)) ./ X(b.base, 2)); new = X(:, 1) + x2 * X(:, 2);
    e = max(abs(new - T)); T = new;
    if e < tol, ct_bundle_check(b, T, T(b.base)); s = ct_bundle_solution(b, sqrt(x2) * p, Ta, T, it); return; end
end
error('ct_bundle:convergence', 'ampacity iteration did not converge');
end
