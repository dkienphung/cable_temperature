function ct_bundle_check(b, T, Tc)
%CT_BUNDLE_CHECK  Warnings as for a single cable: 'ct:propertyRange' and 'ct:rating'.
msg = {};
for i = 1:numel(b.mats)
    m = b.mats{i}; if numel(m.kT) < 2, continue; end
    x = T(b.cell_node(b.cell_mat == i));
    if min(x) < m.kT(1) - 5 || max(x) > m.kT(end) + 5
        msg{end + 1} = sprintf('%s %g-%g degC, calculated %.0f to %.0f degC', m.name, m.kT(1), m.kT(end), min(x), max(x)); %#ok<AGROW>
    end
end
if ~isempty(msg)
    warning('ct:propertyRange', ['temperatures leave the range of the material data ' ...
            '(properties are held constant outside it): %s'], strjoin(msg, ', '));
end
lim = cellfun(@(c) c.max_continuous_temperature, b.cables); [x, w] = max(Tc - lim(:));
if x > 0.05
    warning('ct:rating', '%d of %d conductors above their continuous rating; wire %d reaches %.0f degC (rating %g degC)', ...
            sum(Tc > lim(:) + 0.05), b.n, w, Tc(w), lim(w));
end
end
