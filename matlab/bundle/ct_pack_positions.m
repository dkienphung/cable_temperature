function P = ct_pack_positions(r)
%CT_PACK_POSITIONS  Positions (n x 2) of touching wires with radii r.  Equal wires: hexagonal.  Different sizes: the first
%   group of equal wires is the hexagonal core; the others follow in the given order, each at the free place closest to
%   the middle of the core that touches two placed wires.
r = r(:); n = numel(r);
if max(r) - min(r) <= 1e-9 * max(r), P = ct_hex_positions(n, 2 * r(1)); return; end
P = zeros(n, 2); core = find(abs(r - r(1)) > 1e-9 * max(r), 1) - 1;
P(1:core, :) = ct_hex_positions(core, 2 * r(1));
if core == 1, P(2, :) = [r(1) + r(2), 0]; end
r6 = @(v) round(v * 1e6) / 1e6;
for k = max(core, 2) + 1:n
    q = 1:k - 1; best = [Inf Inf];
    for i = 1:k - 2
        for j = i + 1:k - 1
            Ri = r(i) + r(k); Rj = r(j) + r(k); v = P(j, :) - P(i, :); d = hypot(v(1), v(2));
            if d >= Ri + Rj || d <= abs(Ri - Rj), continue; end
            a = (Ri^2 - Rj^2 + d^2) / (2 * d); h = sqrt(max(Ri^2 - a^2, 0));
            for s = [1 -1]
                p = P(i, :) + a * v / d + s * h * [-v(2), v(1)] / d;
                if all(hypot(P(q, 1) - p(1), P(q, 2) - p(2)) >= (r(q) + r(k)) * (1 - 1e-9))
                    key = [r6(hypot(p(1), p(2)) / max(r)), r6(mod(atan2(p(2), p(1)) + 1e-6, 2 * pi))];
                    if key(1) < best(1) || (key(1) == best(1) && key(2) < best(2)), best = key; P(k, :) = p; end
                end
            end
        end
    end
end
P = P - repmat([sum(P(:, 1) .* r.^2), sum(P(:, 2) .* r.^2)] / sum(r.^2), n, 1);
end
