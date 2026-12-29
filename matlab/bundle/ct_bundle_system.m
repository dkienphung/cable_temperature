function [K, rhs] = ct_bundle_system(b, T, Ta)
%CT_BUNDLE_SYSTEM  Heat balance K T = rhs + (Joule heat) of all nodes, linearised at T (radiation: Newton).
c = ct_const(); H_CONTACT = 1e5;                % solid contact, and air at zero gap (0.3 um of air)
Tc = T(b.cell_node); k = zeros(size(Tc));
for i = 1:numel(b.mats), s = b.cell_mat == i; k(s) = ct_mat_k(b.mats{i}, Tc(s)); end
G1 = 1 ./ (b.rad.ga ./ k(b.rad.ca) + b.rad.gb ./ k(b.rad.cb));
G2 = b.az.g .* 0.5 .* (k(b.az.c(:, 1)) + k(b.az.c(:, 2)));
A = [b.rad.a; b.az.a]; B = [b.rad.b; b.az.b]; G = [G1; G2];
I = {A; B; A; B}; J = {A; B; B; A}; V = {G; G; -G; -G};
if b.n_gap > 0
    n = b.gap.nodes; w = b.gap.wt; Tg = 0.5 * sum(abs(w) .* T(n), 2);
    gas = zeros(size(Tg));
    if ~b.opt.vacuum, [~, ka] = ct_air_props(Tg); gas = 1 ./ (b.gap.g ./ (b.opt.gap_gas_scale * ka) + 1 / H_CONTACT); end
    h = gas + 4 * c.SIGMA * b.gap.eps .* (Tg + c.KELVIN).^3; h(b.gap.contact) = H_CONTACT;
    Gg = h .* b.gap.dy;
    for p = 1:4, for q = 1:4
        I{end + 1, 1} = n(:, p); J{end + 1, 1} = n(:, q); V{end + 1, 1} = Gg .* w(:, p) .* w(:, q); %#ok<AGROW>
    end, end
end
[U, qr, sr, ~, ~, Ts] = ct_bundle_outside(b, T, Ta);
n = b.env.nodes; w = b.env.wt; src = U * Ta - qr + sr .* Ts;
rhs = accumarray(n(:), [w(:, 1) .* src; w(:, 2) .* src], [b.N, 1]);
for p = 1:2, for q = 1:2
    I{end + 1, 1} = n(:, p); J{end + 1, 1} = n(:, q); V{end + 1, 1} = (U + sr) .* w(:, p) .* w(:, q); %#ok<AGROW>
end, end
K = sparse(vertcat(I{:}), vertcat(J{:}), vertcat(V{:}), b.N, b.N);
end
