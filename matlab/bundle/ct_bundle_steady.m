function s = ct_bundle_steady(b, I, Ta, tol)
%CT_BUNDLE_STEADY  Steady temperatures of a bundle for the current per wire I [A] (scalar = the same in all wires).
%   s: T_conductor, T_surface (n x 1) [degC], T_envelope, h_conv, joule, p_conv, p_rad [W/m], T (all nodes).
if nargin < 3 || isempty(Ta), Ta = b.cables{1}.ambient_temperature; end
if nargin < 4, tol = 1e-8; end
I = ct_bundle_currents(b, I); T = (Ta + any(I)) * ones(b.N, 1); D = @(d) sparse(1:b.N, 1:b.N, d, b.N, b.N);
for it = 1:200
    [K, rhs] = ct_bundle_system(b, T, Ta); new = NaN;
    if it > 2                                   % Joule heat implicit in T
        d = zeros(b.N, 1); d(b.base) = -I.^2 .* b.r1; q = rhs; q(b.base) = q(b.base) + I.^2 .* b.r0;
        new = (K + D(d)) \ q;
    end
    if ~all(isfinite(new)) || min(new) < Ta - 1 % lagged (always stable)
        q = rhs; q(b.base) = q(b.base) + I.^2 .* (b.r0 + b.r1 .* T(b.base)); new = K \ q;
    end
    e = max(abs(new - T)); T = new;
    if ~isfinite(e) || max(T) > 3000, break; end
    if e < tol, ct_bundle_check(b, T, T(b.base)); s = ct_bundle_solution(b, I, Ta, T, it); return; end
end
error('ct_bundle:runaway', 'no steady state found below 3000 degC: the current is far too high');
end
