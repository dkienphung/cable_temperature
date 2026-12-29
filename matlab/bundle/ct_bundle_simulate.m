function r = ct_bundle_simulate(b, steps, Ta, currents, dt, T0, tol)
%CT_BUNDLE_SIMULATE  Transient of a bundle, implicit Euler (as the paper).
%   steps: rows [I duration]; I is multiplied by currents (relative current of each wire, default 1).
%   T0: [] = ambient, a number, or the node temperatures .T of a steady solution.
%   r: t, T_conductor, T_surface, currents (rows = times), joule, p_conv, p_rad, stored [W/m], T_end.
if nargin < 3 || isempty(Ta), Ta = b.cables{1}.ambient_temperature; end
if nargin < 4 || isempty(currents), currents = 1; end
if nargin < 5 || isempty(dt), dt = b.opt.dt; end
if nargin < 6 || isempty(T0), T0 = Ta; end
if nargin < 7, tol = 1e-6; end
p = ct_bundle_currents(b, currents); T = T0 .* ones(b.N, 1); t = 0; n = 1; Thigh = T(b.base);
S = {ct_bundle_solution(b, 0 * p, Ta, T, 0)}; r.t = 0; r.stored = 0;
for k = 1:size(steps, 1)
    I = steps(k, 1) * p; m = max(1, ceil(steps(k, 2) / dt - 1e-9)); h = steps(k, 2) / m;
    for j = 1:m
        old = T;
        for it = 1:100
            [K, rhs] = ct_bundle_system(b, T, Ta); C = capacity(b, T) / h;
            d = C; d(b.base) = d(b.base) - I.^2 .* b.r1; q = rhs + C .* old; q(b.base) = q(b.base) + I.^2 .* b.r0;
            new = (K + sparse(1:b.N, 1:b.N, d, b.N, b.N)) \ q;
            e = max(abs(new - T)); T = new;
            if e < tol, break; end
            if ~isfinite(e) || max(T) > 3000, error('ct_bundle:runaway', 'temperature above 3000 degC: the current is far too high'); end
        end
        t = t + h; n = n + 1; S{n} = ct_bundle_solution(b, I, Ta, T, it); r.t(n, 1) = t; r.stored(n, 1) = sum(C .* (T - old)); %#ok<AGROW>
        Thigh = max(Thigh, T(b.base));
    end
end
ct_bundle_check(b, T, Thigh);
pick = @(f) cell2mat(cellfun(@(s) s.(f)', S(:), 'uniformoutput', false));
for f = {'T_conductor', 'T_surface', 'currents', 'joule', 'p_conv', 'p_rad'}, r.(f{1}) = pick(f{1}); end
r.T_end = T;
end

function C = capacity(b, T)
C = zeros(b.N, 1);
for w = 1:b.n, C(b.base(w)) = b.mass(w) * ct_mat_cp(b.cables{w}.conductor_material, T(b.base(w))); end
for i = 1:numel(b.mats)
    s = b.cell_mat == i; C(b.cell_node(s)) = b.cell_vol(s) .* b.mats{i}.density .* ct_mat_cp(b.mats{i}, T(b.cell_node(s)));
end
end
