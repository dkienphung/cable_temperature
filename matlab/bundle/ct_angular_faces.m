function f = ct_angular_faces(ang, w, step, growth)
%CT_ANGULAR_FACES  Cell faces on a circle [rad], refined around the contact angles ang (half-widths w).
if isempty(ang), f = linspace(0, 2 * pi, ceil(2 * pi / step) + 1); f(end) = []; return; end
[a, o] = sort(ang(:)'); w = w(:)'; w = w(o); m = numel(a); f = [];
for k = 1:m
    k2 = mod(k, m) + 1; gap = a(k2) - a(k);
    if k == m, gap = gap + 2 * pi; end
    if gap < 1e-9, continue; end
    f = [f, a(k) + half(gap / 2, w(k), step, growth), a(k) + gap / 2, a(k) + gap - half(gap / 2, w(k2), step, growth)]; %#ok<AGROW>
end
f = unique(round(mod(f, 2 * pi) * 1e12) / 1e12);
end

function f = half(L, w, step, growth)
f = [w / 3, w]; f = f(f < 0.9 * L);
x = 0; if ~isempty(f), x = f(end); end
h = 2 * w / 3;
while true
    h = min(h * growth, step);
    if x + 1.5 * h > L, return; end
    x = x + h; f(end + 1) = x; %#ok<AGROW>
end
end
