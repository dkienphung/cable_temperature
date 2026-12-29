function ct_check_temperatures(m, T_low, T_high, time_above)
%CT_CHECK_TEMPERATURES  Warn if results leave the range of the property tables or exceed the rating.
%   T_low, T_high : lowest / highest temperature of every node;  time_above : time above the
%   continuous rating [s], given for transients only.
%   Only properties that influence the result count: k of insulation and jacket, and for a
%   transient also c_p of all materials.  5 K beyond a table are accepted without a warning.
%   Switch off with warning('off', 'ct:propertyRange') and warning('off', 'ct:rating').
transient = nargin > 3;
c = m.cable; NA = m.opt.nodes(1); NB = m.opt.nodes(2);
mats = {c.conductor_material, c.insulation_material, c.jacket_material};
sel = {1:NA + 1, NA + 1:NA + NB + 1, NA + NB + 1:numel(T_low)};
msg = {};
for i = 1:3
    lo = -Inf; hi = Inf;
    if i > 1 && numel(mats{i}.kT) > 1, lo = mats{i}.kT(1); hi = mats{i}.kT(end); end
    if transient && numel(mats{i}.cpT) > 1, lo = max(lo, mats{i}.cpT(1)); hi = min(hi, mats{i}.cpT(end)); end
    a = min(T_low(sel{i})); b = max(T_high(sel{i}));
    if a < lo - 5 || b > hi + 5
        msg{end + 1} = sprintf('%s %g-%g degC, calculated %.0f to %.0f degC', mats{i}.name, lo, hi, a, b); %#ok<AGROW>
    end
end
if ~isempty(msg)
    warning('ct:propertyRange', ['temperatures leave the range of the material data ' ...
            '(properties are held constant outside it): %s'], strjoin(msg, ', '));
end
peak = T_high(1); limit = c.max_continuous_temperature; sc = c.short_circuit_temperature;
if peak > limit + 0.05
    s = sprintf('the conductor reaches %.0f degC, above the continuous rating of %g degC', peak, limit);
    if transient
        s = sprintf('%s for %.4g s', s, time_above);
        if sc > limit && peak > sc, s = sprintf('%s and above the short-circuit limit of %g degC', s, sc); end
    end
    warning('ct:rating', '%s', s);
end
end
