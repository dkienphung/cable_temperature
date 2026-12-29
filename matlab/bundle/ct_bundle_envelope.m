function E = ct_bundle_envelope(P, r, ds)
%CT_BUNDLE_ENVELOPE  Convex envelope of the wires (a string around the bundle), cut into pieces of about ds.
%   Rows [length, wire hit by the inward normal, angle on that wire, still-air depth, exposed arc length].
n = numel(r); r = r(:); E = zeros(0, 5); phi = 0; last = 2 * pi;
[~, i] = max(round((P(:, 1) + r) / max(r) * 1e9) / 1e9);
while phi < last - 1e-12
    best = last; jn = 0; dn = 0;
    for j = 1:n                                 % next wire that sticks out further than wire i
        v = P(j, :) - P(i, :); d = hypot(v(1), v(2));
        if j == i || d <= abs(r(j) - r(i)), continue; end
        p = atan2(v(2), v(1)) - acos((r(i) - r(j)) / d);
        p = phi + mod(p - phi + 1e-9, 2 * pi) - 1e-9;
        if p < best - 1e-9 || (p < best + 1e-9 && jn > 0 && d > dn), best = p; jn = j; dn = d; end
    end
    best = max(best, phi);
    if best - phi > 1e-9                        % arc on wire i
        m = max(1, ceil(r(i) * (best - phi) / ds - 1e-6)); w = (best - phi) / m;
        E = [E; r(i) * w * ones(m, 1), i * ones(m, 1), phi + ((1:m)' - 0.5) * w, zeros(m, 1), r(i) * w * ones(m, 1)]; %#ok<AGROW>
    end
    phi = best;
    if jn == 0, break; end
    u = [cos(phi); sin(phi)]; t = [-sin(phi); cos(phi)];
    p0 = P(i, :)' + r(i) * u; len = (P(jn, :)' + r(jn) * u - p0)' * t;      % straight part to the next wire
    m = 2 * max(1, ceil(len / (2 * ds) - 1e-6)); dl = len / m;              % even: no piece centred on a cusp
    for k = 1:m
        p = p0 + (k - 0.5) * dl * t;
        x = (P(:, 1) - p(1)) * t(1) + (P(:, 2) - p(2)) * t(2); z = (p(1) - P(:, 1)) * u(1) + (p(2) - P(:, 2)) * u(2);
        s = Inf(n, 1); in = abs(x) < r; s(in) = z(in) - sqrt(r(in).^2 - x(in).^2);
        [sq, q] = min(s);
        if isinf(sq), continue; end
        y = min(max((-x(q) + [-0.5 0.5] * dl) / r(q), -1), 1);
        E(end + 1, :) = [dl, q, phi + asin(-x(q) / r(q)), max(sq, 0), r(q) * (asin(y(2)) - asin(y(1)))]; %#ok<AGROW>
    end
    i = jn;
end
end
