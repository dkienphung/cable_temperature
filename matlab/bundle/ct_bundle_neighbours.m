function L = ct_bundle_neighbours(P, r)
%CT_BUNDLE_NEIGHBOURS  Pairs of wires that share an edge of the power diagram (Voronoi diagram of circles).
%   Rows [i j d angle y0 y1]: centre distance, direction i -> j, limits of the lateral coordinate of the shared edge.
n = numel(r); r = r(:); L = zeros(0, 6);
for i = 1:n
    for j = i + 1:n
        v = P(j, :) - P(i, :); d = hypot(v(1), v(2)); e = v / d; t = [-v(2), v(1)] / d;
        a = (d^2 + r(i)^2 - r(j)^2) / (2 * d); lim = min(r(i), r(j)); q = P(i, :) + a * e;
        k = [1:i - 1, i + 1:j - 1, j + 1:n];
        s = 2 * (t(1) * (P(k, 1) - P(i, 1)) + t(2) * (P(k, 2) - P(i, 2)));
        c = (q(1) - P(k, 1)).^2 + (q(2) - P(k, 2)).^2 - r(k).^2 - (a^2 - r(i)^2);
        z = abs(s) < 1e-12 * d;
        if any(z & c < 0), continue; end
        hi = min([lim; c(~z & s > 0) ./ s(~z & s > 0)]); lo = max([-lim; c(~z & s < 0) ./ s(~z & s < 0)]);
        if hi - lo >= 1e-3 * lim, L(end + 1, :) = [i, j, d, atan2(v(2), v(1)), lo, hi]; end %#ok<AGROW>
    end
end
end
