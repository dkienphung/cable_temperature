function s = ct_bundle_solution(b, I, Ta, T, it)
%CT_BUNDLE_SOLUTION  Results of a bundle calculation from the node temperatures T.
[U, qr, ~, h, Tenv, Ts] = ct_bundle_outside(b, T, Ta);
s.currents = I; s.ambient = Ta; s.T = T; s.T_conductor = T(b.base); s.T_surface = zeros(b.n, 1);
for w = 1:b.n
    nt = numel(b.theta{w}); s.T_surface(w) = sum(b.dtheta{w} .* T(b.base(w) + b.nr * nt + (1:nt)')) / (2 * pi);
end
s.T_envelope = Tenv; s.h_conv = h; s.joule = sum(I.^2 .* (b.r0 + b.r1 .* s.T_conductor));
s.p_conv = sum(U .* (Ts - Ta)); s.p_rad = sum(qr); s.iterations = it;
end
