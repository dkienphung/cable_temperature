function b = ct_bundle(cables, P, varargin)
%CT_BUNDLE  Thermal model of a bundle of parallel insulated wires (port of cable_thermal/bundle.py).
%   b = ct_bundle(cables)                       cables: cell array of ct_cable structs, one per wire
%   b = ct_bundle({cable, n})                   n equal wires
%   b = ct_bundle(cables, P, 'name', value...)  P: n x 2 positions [m] ([] = closest packing), options: ct_bundle_options
%   Then: ct_bundle_steady(b, I, Ta), ct_bundle_ampacity(b, Tmax, ratio, Ta), ct_bundle_simulate(b, steps, Ta).
%
%   Every wire: isothermal conductor and an (r, theta) finite-volume mesh in insulation and jacket.  Between wires:
%   solid contact strip, air conduction and radiation across the local gap.  Outside: convection and radiation from the
%   convex envelope, still air in the grooves.  Assumptions and validation: docs/BUNDLES.md.
if nargin < 2, P = []; end
if ~iscell(cables), cables = {cables}; end
if numel(cables) == 2 && isnumeric(cables{2}), cables = repmat(cables(1), 1, cables{2}); end
o = ct_bundle_options(varargin{:}); n = numel(cables);
b = struct('n', n, 'opt', o); b.cables = cables;
geo = cellfun(@ct_cable_geometry, cables, 'uniformoutput', false);
r = cellfun(@(g) g.R_C, geo); r = r(:); b.r = r;
if isempty(P), P = ct_pack_positions(r); end
b.P = P; b.elevation = o.elevation;
if isempty(b.elevation), b.elevation = cables{1}.elevation; end
L = ct_bundle_neighbours(P, r); b.pairs = L;
near = cell(1, n); width = cell(1, n); wmin = max(o.contact_ratio, 0.003);
for q = 1:size(L, 1)
    i = L(q, 1); j = L(q, 2); rh = 2 * r(i) * r(j) / (r(i) + r(j)); g = L(q, 3) - r(i) - r(j);
    if g < -1e-6 * (r(i) + r(j)), error('ct_bundle:overlap', 'wires %d and %d overlap', i, j); end
    if g < 0.3 * rh && L(q, 5) < 0 && L(q, 6) > 0
        near{i}(end + 1) = mod(L(q, 4), 2 * pi); width{i}(end + 1) = wmin * rh / r(i);
        near{j}(end + 1) = mod(L(q, 4) + pi, 2 * pi); width{j}(end + 1) = wmin * rh / r(j);
    end
end
nb = o.radial_cells(1); nc = o.radial_cells(2); nr = nb + nc; b.nr = nr;
b.theta = cell(1, n); b.dtheta = cell(1, n); b.base = zeros(n, 1); b.mats = {};
N = 0; cells = 0; ra = {}; rb = {}; rga = {}; rgb = {}; rca = {}; rcb = {}; aa = {}; ab = {}; ag = {}; ac = {}; cn = {}; cv = {}; cm = {};
for w = 1:n
    c = cables{w}; g = geo{w};
    f = ct_angular_faces(near{w}, width{w}, o.angular_step * pi / 180, o.angular_growth); nt = numel(f);
    dth = diff([f, f(1) + 2 * pi])'; b.theta{w} = f' + 0.5 * dth; b.dtheta{w} = dth;
    N = N + 1; b.base(w) = N;                                       % conductor node, then nr + 1 rings of nt nodes
    s = cumsum(o.radial_growth.^(-(0:nc - 1)));
    rf = [linspace(g.R_A, g.R_B, nb + 1), g.R_B + (g.R_C - g.R_B) * s / s(end)]; rm = 0.5 * (rf(2:end) + rf(1:end - 1));
    b.radii{w} = [g.R_A, rm, g.R_C];
    [b.mats, mb] = material(b.mats, c.insulation_material); [b.mats, mc] = material(b.mats, c.jacket_material);
    it = (1:nt)'; jt = [2:nt, 1]'; node = @(ir) N + (ir - 1) * nt + it; cel = @(ir) cells + (ir - 1) * nt + it;
    for ir = 1:nr
        cn{end + 1} = node(ir); cv{end + 1} = 0.5 * (rf(ir + 1)^2 - rf(ir)^2) * dth; %#ok<AGROW>
        cm{end + 1} = (mb * (ir <= nb) + mc * (ir > nb)) * ones(nt, 1); %#ok<AGROW>
        if ir == 1
            ra{end + 1} = N * ones(nt, 1); rga{end + 1} = zeros(nt, 1); rca{end + 1} = cel(1); %#ok<AGROW>
        else
            ra{end + 1} = node(ir - 1); rga{end + 1} = log(rf(ir) / rm(ir - 1)) ./ dth; rca{end + 1} = cel(ir - 1); %#ok<AGROW>
        end
        rb{end + 1} = node(ir); rgb{end + 1} = log(rm(ir) / rf(ir)) ./ dth; rcb{end + 1} = cel(ir); %#ok<AGROW>
        aa{end + 1} = node(ir); q = node(ir); ab{end + 1} = q(jt); %#ok<AGROW>
        ag{end + 1} = log(rf(ir + 1) / rf(ir)) ./ (0.5 * (dth + dth(jt))); q = cel(ir); ac{end + 1} = [q, q(jt)]; %#ok<AGROW>
    end
    ra{end + 1} = node(nr); rb{end + 1} = node(nr + 1); rga{end + 1} = log(rf(end) / rm(end)) ./ dth; %#ok<AGROW>
    rgb{end + 1} = zeros(nt, 1); rca{end + 1} = cel(nr); rcb{end + 1} = cel(nr); %#ok<AGROW>
    N = N + (nr + 1) * nt; cells = cells + nr * nt;
end
b.N = N; b.cell_node = vertcat(cn{:}); b.cell_vol = vertcat(cv{:}); b.cell_mat = vertcat(cm{:});
b.rad = struct('a', vertcat(ra{:}), 'b', vertcat(rb{:}), 'ga', vertcat(rga{:}), 'gb', vertcat(rgb{:}), 'ca', vertcat(rca{:}), 'cb', vertcat(rcb{:}));
b.az = struct('a', vertcat(aa{:}), 'b', vertcat(ab{:}), 'g', vertcat(ag{:}), 'c', vertcat(ac{:}));
b.r0 = cellfun(@(c) ct_cable_resistance(c, 0), cables); b.r1 = cellfun(@(c) ct_cable_resistance(c, 1), cables) - b.r0;
b.r0 = b.r0(:); b.r1 = b.r1(:); b.mass = cellfun(@(g) g.mass, geo); b.mass = b.mass(:);

%% Links across the gaps
rec = cell(size(L, 1), 1);                                          % i, j, angle on i, angle on j, dy, gap, contact
for q = 1:size(L, 1)
    i = L(q, 1); j = L(q, 2); d = L(q, 3); ang = L(q, 4); y0 = L(q, 5); y1 = L(q, 6);
    rh = 2 * r(i) * r(j) / (r(i) + r(j)); touching = d - r(i) - r(j) < 1e-6 * rh; bc = o.contact_ratio * rh * touching;
    gap = @(y) d - sqrt(max(r(i)^2 - y.^2, 0)) - sqrt(max(r(j)^2 - y.^2, 0)); gb = gap(bc) * touching;
    lo = max(y0, -bc); hi = min(y1, bc); Y = zeros(0, 3);           % y, dy, contact
    if hi > lo, e = linspace(lo, hi, 5); Y = [Y; mid(e), abs(diff(e))', ones(4, 1)]; end %#ok<AGROW>
    x = ((0:o.gap_points) / o.gap_points).^1.7;                     % points crowd towards the contact
    for s = [1 -1]
        if s > 0, first = y0; last = y1; else, first = -y1; last = -y0; end
        start = max(bc, first);
        if last > start, e = s * (start + (last - start) * x); Y = [Y; mid(e), abs(diff(e))', zeros(o.gap_points, 1)]; end %#ok<AGROW>
    end
    m = size(Y, 1); y = Y(:, 1);
    rec{q} = [i * ones(m, 1), j * ones(m, 1), ang + asin(y / r(i)), ang + pi - asin(y / r(j)), Y(:, 2), max(gap(y) - gb, 0), Y(:, 3)];
end
R = vertcat(rec{:}); b.n_gap = size(R, 1);
eps_w = cellfun(@(c) c.emissivity, cables); eps_w = eps_w(:);
if b.n_gap > 0
    [ni, wi] = surface_weights(b, R(:, 1), R(:, 3)); [nj, wj] = surface_weights(b, R(:, 2), R(:, 4));
    b.gap = struct('nodes', [ni, nj], 'wt', [wi, -wj], 'dy', R(:, 5), 'g', R(:, 6), 'contact', R(:, 7) > 0, ...
                   'eps', 1 ./ (1 ./ eps_w(R(:, 1)) + 1 ./ eps_w(R(:, 2)) - 1));
end

%% Links to the surroundings
E = ct_bundle_envelope(P, r, min(r) / 8);
[en, ew] = surface_weights(b, E(:, 2), mod(E(:, 3), 2 * pi));
b.perimeter = sum(E(:, 1)); b.equivalent_diameter = b.perimeter / pi; b.exposed = sum(E(:, 5));
b.env = struct('dl', E(:, 1), 'depth', E(:, 4), 'nodes', en, 'wt', ew, ...
               'eps', 1 ./ (1 + b.perimeter / b.exposed * (1 ./ eps_w(E(:, 2)) - 1)));
end

function y = mid(e)
y = 0.5 * (e(2:end) + e(1:end - 1))';
end

function [M, i] = material(M, m)
for i = 1:numel(M), if isequal(M{i}, m), return; end, end
M{end + 1} = m; i = numel(M);
end

function [nodes, wt] = surface_weights(b, w, ang)
% linear interpolation of the surface temperature of wires w at angles ang
nodes = zeros(numel(ang), 2); wt = nodes;
for q = unique(w)'
    s = find(w == q); th = b.theta{q}; nt = numel(th); rel = [th - th(1); 2 * pi];
    a = mod(ang(s) - th(1), 2 * pi);
    k = sum(bsxfun(@ge, a, rel(1:nt)'), 2); k2 = mod(k, nt) + 1;
    f = (a - rel(k)) ./ (rel(k + 1) - rel(k)); base = b.base(q) + b.nr * nt;
    nodes(s, :) = [base + k, base + k2]; wt(s, :) = [1 - f, f];
end
end
