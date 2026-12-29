function ct_bundle_plot(ax, b, s, clim)
%CT_BUNDLE_PLOT  Cross-section with the temperature field, conductor temperatures as numbers; lengths in mm.
hold(ax, 'on');
for w = 1:b.n
    th = b.theta{w}; nt = numel(th); t = [th; th(1) + 2 * pi]; R = b.radii{w} * 1e3; base = b.base(w); x = b.P(w, :) * 1e3;
    F = [s.T(base) * ones(nt, 1), reshape(s.T(base + (1:(b.nr + 1) * nt)), nt, b.nr + 1)]; F = [F; F(1, :)]; %#ok<AGROW>
    surface(x(1) + cos(t) * R, x(2) + sin(t) * R, zeros(size(F)), F, 'parent', ax, 'edgecolor', 'none', 'facecolor', 'interp');
    p = linspace(0, 2 * pi, 60)';
    patch(x(1) + R(1) * cos(p), x(2) + R(1) * sin(p), s.T(base) * ones(60, 1), 'parent', ax, 'edgecolor', [.42 .42 .4]);
    plot(ax, x(1) + R(end) * cos(p), x(2) + R(end) * sin(p), 'color', [.42 .42 .4]);
    dark = (s.T(base) - clim(1)) / (clim(2) - clim(1)) > 0.6;
    text(x(1), x(2), 1, sprintf('%.0f', s.T(base)), 'parent', ax, 'horizontalalignment', 'center', 'fontsize', 9, 'color', dark * [1 1 1]);
end
caxis(ax, clim); axis(ax, 'equal'); xlabel(ax, 'x [mm]'); ylabel(ax, 'y [mm]');
end
