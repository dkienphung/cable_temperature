%RUN_TESTS  Verification of the MATLAB/Octave implementation.
%
%   >> run_tests
%
%   Formula and solver checks (TDMA, mesh areas of Eqs. 6-24, energy conservation, analytic
%   steady state, adiabatic short circuit vs IEC 60949, Eq. 25 vs IEEE 738, Churchill-Chu,
%   IEC 60287 iteration) and parity with the Python package (test sequences of Figs. 9 and 11,
%   wire ampacities of the database, bundled wires).  Prints PASS/FAIL per test; errors at the end if any fail.

clear; clc;
root = setup_paths();
ws0 = warning; warning('off', 'ct:propertyRange'); warning('off', 'ct:rating');   % tested separately below
check = @(name, ok, msg) fprintf('%-62s %s  %s\n', name, ct_passfail(ok), msg);
nfail = 0;

%% TDMA vs direct solver (Eqs. 3-4)
n = 28; a = -rand(1, n); c = -rand(1, n); a(1) = 0; c(end) = 0; b = 3 + rand(1, n); d = rand(1, n);
A = diag(b) + diag(a(2:end), -1) + diag(c(1:end - 1), 1);
e = max(abs(ct_tdma(a, b, c, d) - (A \ d')'));
ok = e < 1e-12; nfail = nfail + ~ok; check('TDMA = dense solve', ok, sprintf('max diff %.1e', e));
e = max(abs(ct_solve_tridiag(a, b, c, d) - (A \ d')'));
ok = e < 1e-12; nfail = nfail + ~ok; check('sparse tridiagonal solve = dense solve', ok, sprintf('max diff %.1e', e));

%% Mesh of the paper (Eqs. 6, 9, 12, 15, 18, 21, 24)
for name = {'cable70', 'cable150'}
    cab = ct_cable_preset(name{1}); m = ct_model(cab); g = m.geom;
    ok = m.n == 28 && abs(sum(m.S(:, 1)) - pi * g.R_A^2) < 1e-15 && ...
         abs(sum(m.S(:, 2)) - pi * (g.R_B^2 - g.R_A^2)) < 1e-15 && abs(sum(m.S(:, 3)) - pi * (g.R_C^2 - g.R_B^2)) < 1e-15 && ...
         abs(m.S(1, 1) - pi * (0.5 * m.dx(1))^2) < 1e-18 && abs(sum(m.joule_share) - 1) < 1e-12 && ...
         abs(sum(m.rho(1) * m.S(:, 1)) - cab.conductor_mass_per_length) < 1e-12;
    nfail = nfail + ~ok; check(['mesh areas, perimeters, mass: ' name{1}], ok, sprintf('%d nodes', m.n));
end

%% Current steps that are not multiples of dt; exact end time
c1 = cab; c1.alpha = 0; m = ct_model(c1);
ws = warning('off', 'ct_simulate:shortStep');
e = 0;
for tp = [4 6 13]
    r = ct_simulate(m, [2000 tp; 0 100 - tp]);
    e = max(e, abs(sum(r.joule(2:end) .* diff(r.t)) / (2000^2 * ct_cable_resistance(c1, 20) * tp) - 1));
end
lastwarn(''); warning('on', 'ct_simulate:shortStep'); ct_simulate(m, [2000 4; 0 96]); [~, id] = lastwarn();
warning(ws);
ok = e < 1e-10 && strcmp(id, 'ct_simulate:shortStep'); nfail = nfail + ~ok;
check('Joule energy of 4, 6, 13 s pulses at dt = 10 s; warning given', ok, sprintf('max rel. error %.1e', e));
r = ct_simulate(m, 200, 19, 26); ok = r.t(end) == 26 && ct_energy_error(r) < 1e-8; nfail = nfail + ~ok;
check('simulation ends exactly at t_end', ok, '');

%% Misspelled options are rejected; cache key follows the settings
ok = true;
bad = {{'convetion', 'paper'}, {'convection', 'papr'}, {'radiation', 'implicit'}};
for k = 1:numel(bad)
    try, ct_model(cab, [], bad{k}{:}); ok = false; catch, end %#ok<CTCH>
end
nfail = nfail + ~ok; check('unknown option names and invalid values are errors', ok, '');
k1 = ct_cache_key(struct('AMBIENT', 30, 'CONV', 'ieee738')); k2 = ct_cache_key(struct('AMBIENT', 70, 'CONV', 'ieee738'));
ok = strcmp(k1, ct_cache_key(struct('AMBIENT', 30, 'CONV', 'ieee738'))) && ~strcmp(k1, k2); nfail = nfail + ~ok;
check('wire-study cache key changes with the settings', ok, '');

%% Warnings for results outside the property data or above the rating; ampacity limit; datasheet resistance
warning('on', 'ct:propertyRange'); warning('on', 'ct:rating');
c70 = ct_cable_preset('cable70'); m = ct_model(c70); ids = cell(1, 3);
w = ct_wire_find('2840/7'); mw = ct_model(ct_wire_to_cable(w, 30), [], 'convection', 'morgan');
quiet = {@() ct_simulate(m, c70.test_steps), @() ct_steady_state(m, 200), @() ct_ampacity(m, 70), @() ct_ampacity(mw, 200, 30)};
ok = true;
for k = 1:numel(quiet)      % only the model's own warnings count: Octave 11 also records messages about its library
    lastwarn('', ''); quiet{k}(); [~, id] = lastwarn(); ok = ok && ~strncmp(id, 'ct:', 3);
end
lastwarn('', ''); ct_ampacity(m, 90); [~, ids{1}] = lastwarn();
lastwarn('', ''); ct_steady_state(m, 1000); [~, ids{2}] = lastwarn();
lastwarn('', ''); ct_simulate(m, [9270 1.5; 0 1], [], [], 90, 0.01); [sc, ids{3}] = lastwarn();
warning('off', 'ct:propertyRange'); warning('off', 'ct:rating');
ok = ok && isequal(ids, {'ct:propertyRange', 'ct:rating', 'ct:rating'}) && ~isempty(strfind(sc, 'short-circuit limit of 250')); %#ok<STREMP>
nfail = nfail + ~ok; check('warnings: property range, rating, short-circuit limit; no false alarm', ok, '');
ok = true;
for Tm = [30 25]
    try, ct_ampacity(m, Tm, 30); ok = false; catch err, ok = ok && strcmp(err.identifier, 'ct_ampacity:Tmax'); end
end
nfail = nfail + ~ok; check('ampacity: clear error if the limit is not above the ambient', ok, '');
w1 = ct_wire_find('6830'); w2 = ct_wire_find('6831');
ok = abs(w1.r20 * 304.8 - 1.738) < 1e-3 && abs(w2.r20 * 304.8 - 1.093) < 1e-3; nfail = nfail + ~ok;
check('impossible datasheet resistance (6830, 6831) replaced', ok, sprintf('%.3f, %.3f ohm/kft', w1.r20 * 304.8, w2.r20 * 304.8));

%% IEC 60949 non-adiabatic factor: published example and X, Y table (sources: docs/FORMULAS.md, section 7)
tab = [1.7e6 5 .29 .06 .40 .08; 1.7e6 6 .27 .05 .37 .07; 2.4e6 3.5 .41 .12 .57 .16; 2e6 3.5 .38 .10 .52 .14; 2e6 5 .32 .07 .44 .10];
e = 0;
for k = 1:size(tab, 1)
    [~, X1, Y1] = ct_iec60949_factor(1, 70, 3.45e6, tab(k, 1), tab(k, 2));
    [~, X2, Y2] = ct_iec60949_factor(1, 70, 2.5e6, tab(k, 1), tab(k, 2));
    e = max(e, max(abs([X1 Y1 X2 Y2] - tab(k, 3:6))));
end
ep = ct_iec60949_factor(0.5, 121.91); ok = e < 0.0051 && abs(ep - 1.0134) < 2e-4; nfail = nfail + ~ok;
check('IEC 60949 non-adiabatic factor = published example and table', ok, sprintf('%.4f, max table diff %.4f', ep, e));

%% Discrete energy conservation
cab = ct_cable_preset('cable70');
for rad = {'explicit', 'linearized'}
    r = ct_simulate(ct_model(cab, [], 'radiation', rad{1}), cab.test_steps);
    e = ct_energy_error(r); ok = e < 1e-8; nfail = nfail + ~ok;
    check(['energy balance (' rad{1} ' radiation)'], ok, sprintf('%.1e W/m', e));
end

%% Steady state vs analytic cylinder solution (constant properties)
cu = ct_material_constant('cu', 8960, 390, 398); ins = ct_material_constant('ins', 920, 2000, 0.33); jac = ct_material_constant('jac', 1400, 1000, 0.14);
c0 = cab; c0.conductor_material = cu; c0.insulation_material = ins; c0.jacket_material = jac; c0.alpha = 0;
for N = [9 40]
    m = ct_model(c0, [], 'nodes', [N N N]);
    T = ct_steady_state(m, 200);
    q = 200^2 * ct_cable_resistance(c0, 20); g = m.geom;
    TBC = T(end) + q / (2 * pi * 0.14) * log(g.R_C / g.R_B);
    TAB = TBC + q / (2 * pi * 0.33) * log(g.R_B / g.R_A);
    T0 = TAB + q / (4 * pi * 398);
    tol = [0.02 0.002]; tol = tol((N == 40) + 1) * (T0 - T(end));
    ok = abs(T(m.probes.insulation_jacket) - TBC) < tol && abs(T(m.probes.conductor_insulation) - TAB) < tol && abs(T(1) - T0) < tol;
    nfail = nfail + ~ok; check(sprintf('steady state vs analytic (N = %d)', N), ok, sprintf('dT_AB err %.1e K', abs(T(m.probes.conductor_insulation) - TAB)));
end

%% Adiabatic short circuit vs IEC 60949
rho20 = 1.7241e-8; beta = 234.5; sig = 3.45e6; S = 70e-6;
cs = cab; cs.resistivity_T0 = rho20; cs.alpha = 1 / (beta + 20); cs.effective_cross_section = S;
cs.conductor_mass_per_length = 8960 * S; cs.conductor_material = ct_material_constant('cu', 8960, sig / 8960, 398);
cs.insulation_material = ct_material_constant('i', 1e-9, 1, 1e-12); cs.jacket_material = cs.insulation_material;
K = ct_iec60949('K', sig, rho20, [], [], [], beta);
m = ct_model(cs, [], 'adiabatic', true);
r = ct_simulate(m, 10000, 90, 1, 90, 5e-4, 100);
Tf = ct_iec60949('final', 10000, 1, 70, 90, K, beta);
ok = abs(K - 226) < 0.5 && abs(r.T(end, 1) - Tf) < 0.05; nfail = nfail + ~ok;
check('adiabatic short circuit = IEC 60949', ok, sprintf('K = %.1f, model %.2f vs IEC %.2f degC', K, r.T(end, 1), Tf));

%% Surface heat transfer formulas
D = cab.conductor_diameter + 2 * (cab.insulation_thickness + cab.jacket_thickness); Ts = 45; Ta = 19;
qcn = 3.645 * ct_air_density(Ts, Ta)^0.5 * D^0.75 * (Ts - Ta)^1.25;           % IEEE 738-2012 Eq. (5a)
h = ct_h_natural(Ts, Ta, D, 0, 'ieee738');
ok = abs(h * pi * D * (Ts - Ta) - qcn) < 1e-10 && abs(ct_h_natural(Ts, Ta, D, 0, 'paper') * ct_air_density(Ts, Ta)^0.25 - h) < 1e-10;
nfail = nfail + ~ok; check('Eq. 25 corrected = IEEE 738 q_cn; printed differs by rho^0.25', ok, '');
ok = ct_air_density(30, 20, 0, true) < 0.7 && abs(ct_air_density(20, 20) - 1.293 / (1 + 0.00367 * 20)) < 1e-12;
nfail = nfail + ~ok; check('Eq. 26 needs degC (kelvin reading gives ~0.6 kg/m3)', ok, '');
nu = (0.6 + 0.387 * 1e4^(1/6) / (1 + (0.559 / 0.7)^(9/16))^(8/27))^2;
ok = abs(ct_nusselt_cc(1e4, 0.7) - nu) < 1e-12 && abs(nu - 4.366) < 2e-3 && abs(ct_nusselt_cc(0, 0.7) - 0.36) < 1e-12;
nfail = nfail + ~ok; check('Churchill-Chu Nusselt (hand value, Ra->0 limit)', ok, sprintf('Nu(1e4) = %.3f', nu));
ok = ct_h_churchill_chu(60, 20, 0.5e-3) > 1.6 * ct_h_natural(60, 20, 0.5e-3, 0, 'ieee738');
nfail = nfail + ~ok; check('thin wire: Churchill-Chu h > 1.6 x Eq. 25', ok, '');

%% IEC 60287 iteration self-consistency
q = ct_iec60287_free_air(cab, 90, 30, 1 / 3.5, 1 / 5.0);
W = q.I^2 * q.R;
ok = abs(W * q.T4 - q.dtheta_s) / q.dtheta_s < 1e-8 && abs(W * (q.T1 + q.T3 + q.T4) - 60) < 1e-6;
nfail = nfail + ~ok; check('IEC 60287 free-air iteration', ok, sprintf('I = %.1f A', q.I));

%% Parity with the Python package: test sequences (Figs. 9 and 11)
for name = {'cable70', 'cable150'}
    cab = ct_cable_preset(name{1});
    r = ct_simulate(ct_model(cab), cab.test_steps);
    Py = dlmread(fullfile(root, 'reference', ['python_' name{1} '_test_sequence.csv']), ',', 1, 0);
    e = max(max(abs(r.T(:, [1 10 19 28]) - Py(:, 4:7))));
    ok = e < 2e-4 && size(Py, 1) == numel(r.t); nfail = nfail + ~ok;
    check(['Python parity, test sequence ' name{1}], ok, sprintf('max |dT| %.1e K (CSV has 6 digits)', e));
end

%% Parity with the Python package: wire ampacities
fid = fopen(fullfile(root, 'reference', 'python_wire_results.csv'));
hdr = strsplit(fgetl(fid), ','); py = textscan(fid, repmat('%q', 1, numel(hdr)), 'Delimiter', ','); fclose(fid);
pcol = @(nm) py{find(strcmp(hdr, nm))};
pparts = pcol('part'); pI = str2double(pcol('I_rated_A')); pI2 = str2double(pcol('I_rated_A_eq25')); pI3 = str2double(pcol('I_rated_A_churchill_chu'));
test_parts = {'3051', '2840/7', '391000', '780001', 'PV0430', '6714', 'AZ221934', '2636', '5951', '1636'};
emax = 0;
for k = 1:numel(test_parts)
    w = ct_wire_find(test_parts{k}); c = ct_wire_to_cable(w, 30); j = find(strcmp(pparts, w.part_number));
    I1 = ct_ampacity(ct_model(c, [], 'convection', 'morgan'), min(w.temp_max_C, 300), 30);
    I3 = ct_ampacity(ct_model(c, [], 'convection', 'churchill_chu'), min(w.temp_max_C, 300), 30);
    I2 = ct_ampacity(ct_model(c, [], 'convection', 'ieee738'), min(w.temp_max_C, 300), 30);
    emax = max([emax, abs(I1 / pI(j) - 1), abs(I2 / pI2(j) - 1), abs(I3 / pI3(j) - 1)]);
end
ok = emax < 1e-5; nfail = nfail + ~ok;
check(sprintf('Python parity, ampacity of %d wires, 3 convection laws', numel(test_parts)), ok, sprintf('max rel. diff %.1e', emax));

%% Simulink step function (no Simulink needed): emulate the discrete loop of build_cable_simulink_model
cab = ct_cable_preset('cable70'); m = ct_model(cab);
assignin('base', 'CT_MODEL', m); clear ct_simulink_step
edges = [0; cumsum(cab.test_steps(:, 2))]; T = cab.ambient_temperature * ones(m.n, 1);
nsteps = round(edges(end) / m.opt.dt); Tlog = zeros(nsteps + 1, m.n); Tlog(1, :) = T';
for k = 1:nsteps
    t = (k - 1) * m.opt.dt;
    I = cab.test_steps(find(edges(1:end - 1) <= t + m.opt.dt / 2, 1, 'last'), 1);   % 1-D Lookup Table (flat)
    T = ct_simulink_step(T, I, cab.ambient_temperature);                             % MATLAB Function block
    Tlog(k + 1, :) = T';
end
r = ct_simulate(m, cab.test_steps);
e = max(abs(Tlog(:) - r.T(:))); ok = e < 1e-12; nfail = nfail + ~ok;
check('Simulink step (Unit Delay + lookup + ct_simulink_step) = ct_simulate', ok, sprintf('max |dT| %.1e K', e));

%% Bundled wires (matlab/bundle)
w22 = ct_wire_to_cable(ct_wire_find('3051'), 30); w16 = ct_wire_to_cable(ct_wire_find('3057'), 30);
fid = fopen(fullfile(root, 'reference', 'python_bundle_results.csv')); fgetl(fid);
ref = textscan(fid, '%s %f %f %f %f %f %f', 'delimiter', ','); fclose(fid); ref = [ref{2:7}];
mix = [repmat({w16}, 1, 3), repmat({w22}, 1, 16)]; ratio = [15 * ones(3, 1); 2 * ones(16, 1)];
b7 = ct_bundle({w22, 7}); nasa = ct_json('bundle_tests_nasa.json');
sol = {ct_bundle_steady(b7, 5, 30), ct_bundle_ampacity(ct_bundle({w22, 19}), 105, 1, 30), ...
       ct_bundle_steady(ct_bundle(mix), ratio, 30), ct_bundle_steady(ct_bundle(mix, [], 'air_speed', 1), ratio, 30), ...
       ct_bundle_steady(ct_bundle({ct_nasa_wire(nasa, '20 XL-ETFE'), 32}, [], 'vacuum', true), 4.886, 21.8)};
got = zeros(5, 6);
for i = 1:5, s = sol{i}; got(i, :) = [s.currents(1), max(s.T_conductor), min(s.T_conductor), s.T_envelope, s.p_conv, s.p_rad]; end
e = max(max(abs(got - ref(1:5, :)))); ok = e < 1e-5; nfail = nfail + ~ok;
check('bundles: Python parity, 5 steady cases', ok, sprintf('max diff %.1e (A, degC, W/m)', e));
rb = ct_bundle_simulate(b7, [6 60; 0 30], 30, 1, 3, [], 1e-9); j = [21; numel(rb.t)];
got = [rb.currents(j, 1), max(rb.T_conductor(j, :), [], 2), min(rb.T_conductor(j, :), [], 2), rb.p_conv(j), rb.p_rad(j)];
e = max(max(abs(got - ref(6:7, [1 2 3 5 6])))); ok = e < 1e-5; nfail = nfail + ~ok;
check('bundles: Python parity, transient', ok, sprintf('max diff %.1e', e));
e = max(abs(rb.stored(2:end) - rb.joule(2:end) + rb.p_conv(2:end) + rb.p_rad(2:end)));
e = max([e, cellfun(@(s) abs(s.joule - s.p_conv - s.p_rad), sol)]); ok = e < 1e-6; nfail = nfail + ~ok;
check('bundles: energy balance, steady and transient', ok, sprintf('max %.1e W/m', e));
s = ct_bundle_steady(ct_bundle(w22), 8, 30); m = ct_model(w22, [], 'convection', 'morgan', 'nodes', [21 21 21]);
T = ct_steady_state(m, 8, 30); e = max(abs([s.T_conductor - T(1), s.T_surface - T(end)])); ok = e < 0.05; nfail = nfail + ~ok;
check('bundles: one wire = single-cable model', ok, sprintf('max |dT| %.4f K at %.0f degC', e, T(1)));
d = 2 * b7.r(1); e = 0; nn = [1 2 3 7 19 37]; side = [0 2 3 6 12 18];
for i = 1:6, E = ct_bundle_envelope(ct_hex_positions(nn(i), d), d / 2 * ones(nn(i), 1), d / 16); e = max(e, abs(sum(E(:, 1)) / d - pi - side(i))); end
ok = e < 1e-9; nfail = nfail + ~ok; check('bundles: length of the envelope, 1 to 37 wires', ok, sprintf('max diff %.1e diameters', e));
ids = {'', '', ''};
try, ct_bundle_ampacity(b7, 30, 1, 30); catch err, ids{1} = err.identifier; end
try, ct_bundle_steady(b7, [1 2], 30); catch err, ids{2} = err.identifier; end
try, ct_bundle(w22, [], 'contact', 1); catch err, ids{3} = err.identifier; end
ok = isequal(ids, {'ct_ampacity:Tmax', 'ct_bundle:currents', 'ct_options:field'}); nfail = nfail + ~ok;
check('bundles: wrong limits, currents and options are errors', ok, '');
[~, Nu, Ra] = ct_h_morgan([60 200], 30, [1.6e-3 30e-3], 0); hand = [1.02 * Ra(1)^0.148, 0.48 * Ra(2)^0.25];
ok = Ra(1) > 1e-2 && Ra(1) < 100 && Ra(2) > 1e4 && Ra(2) < 1e7 && max(abs(Nu ./ hand - 1)) < 1e-12; nfail = nfail + ~ok;
check('Morgan (1975) correlation', ok, sprintf('Ra = %.3g and %.3g', Ra));

%% Database contents
P = ct_alpha_parts(); awgs = cellfun(@(p) p.awg, P, 'uniformoutput', false);
ok = numel(P) == 337 && all(ismember({'36', '30', '22', '10', '4', '1', '1/0'}, awgs)) && ...
     abs(ct_awg_diameter('1/0') - 8.252e-3) / 8.252e-3 < 1e-3 && abs(ct_awg_diameter(36) - 0.127e-3) < 1e-12;
[nn, dd] = ct_parse_stranding('133(7x19)/29', '8'); ok = ok && nn == 133 && abs(dd - ct_awg_diameter(29)) < 1e-15;
nfail = nfail + ~ok; check('wire database: 337 parts, 36 ... 1/0 AWG, AWG/stranding parsing', ok, '');

warning(ws0);
fprintf('\n%d test(s) failed\n', nfail);
if nfail > 0, error('run_tests:failed', '%d test(s) failed', nfail); end
