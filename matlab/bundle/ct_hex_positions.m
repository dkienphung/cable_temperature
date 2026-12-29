function P = ct_hex_positions(n, pitch)
%CT_HEX_POSITIONS  n points (n x 2) of a hexagonal lattice closest to a common centre, centred on the centroid.
%   The centre is a lattice site, the middle of a triangle or of a bond, whichever is most compact.
m = ceil(sqrt(n)) + 2;
[b, a] = meshgrid(-m:m, -m:m);
X = [a(:) + 0.5 * b(:), sqrt(3) / 2 * b(:)];
r6 = @(v) round(v * 1e6) / 1e6;
C = [0 0; 0.5 sqrt(3) / 6; 0.5 0]; best = Inf;
for k = 1:3
    d = hypot(X(:, 1) - C(k, 1), X(:, 2) - C(k, 2));
    ang = mod(atan2(X(:, 2) - C(k, 2), X(:, 1) - C(k, 1)) + 1e-6, 2 * pi);
    [~, i] = sortrows([r6(d), r6(ang)]);
    Q = X(i(1:n), :); Q = Q - repmat(mean(Q, 1), n, 1);
    s = r6(sum(Q(:).^2));
    if s < best, best = s; P = pitch * Q; end
end
end
