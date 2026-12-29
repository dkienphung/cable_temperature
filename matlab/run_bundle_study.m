%RUN_BUNDLE_STUDY  Bundled wires: validation with NASA's measurements, derating factors, temperatures inside a bundle.
%
%   >> run_bundle_study               % results/bundles/ : CSV, summary.txt, figures
%
%   Model, assumptions and sources: docs/BUNDLES.md.  The Python version (python -m cable_thermal bundle-study)
%   covers more wire types and the comparison with an independent field solution.

clear; clc;
root = setup_paths();
ws0 = warning; warning('off', 'ct:propertyRange'); warning('off', 'ct:rating');   % rated temperatures are reached on purpose here
out = fullfile(root, 'results', 'bundles');
if ~exist(out, 'dir'), mkdir(out); end
P = ct_palette(); deg = char(176); L = {}; t0 = tic; AMBIENT = 30;

%% 1. NASA/TM-2018-220114: 27 bundles of 32 wires and 48 single wires
d = ct_json('bundle_tests_nasa.json');
sets = {'single_wire', 1; 'bundle_of_32', 32}; rows = cell(0, 9);
for k = 1:2
    R = ct_as_cell(d.(sets{k, 1})); n = sets{k, 2}; last = ''; b = [];
    for i = 1:numel(R)
        q = R{i};                                    % run, wire, vacuum, ambient, current, measured, NASA model
        id = sprintf('%s %d', q{2}, q{3});
        if ~strcmp(id, last), b = ct_bundle({ct_nasa_wire(d, q{2}), n}, [], 'vacuum', logical(q{3})); last = id; end
        s = ct_bundle_steady(b, q{5}, q{4}, 1e-6); T = max(s.T_conductor);
        rows(end + 1, :) = {n, q{1}, q{2}, logical(q{3}), q{4}, q{5}, q{6}, T, T - q{6}}; %#ok<SAGROW>
    end
end
ct_write_csv(fullfile(out, 'nasa_validation_matlab.csv'), {'wires', 'run', 'wire', 'vacuum', 'ambient_C', 'current_A', ...
    'measured_C', 'model_C', 'error_K'}, rows);
n = [rows{:, 1}]'; vac = [rows{:, 4}]'; Tm = [rows{:, 7}]'; Tc = [rows{:, 8}]'; e = Tc - Tm;
fit = n == 32 & vac & strcmp(rows(:, 3), '20 XL-ETFE');          % the 5 runs used to fit the contact width
S = {'32 wires, vacuum, used for the fit', fit; '32 wires, air (predicted)', n == 32 & ~vac; ...
     '32 wires, vacuum, other wires (predicted)', n == 32 & vac & ~fit; 'single wire, air (predicted)', n == 1 & ~vac; ...
     'single wire, vacuum (predicted)', n == 1 & vac};
L{end + 1} = 'NASA/TM-2018-220114, calculated - measured conductor temperature:';
for i = 1:5
    x = e(S{i, 2}); L{end + 1} = sprintf('  %-42s %2d runs  mean %+5.1f K  rms %4.1f K  largest %4.1f K', S{i, 1}, numel(x), mean(x), sqrt(mean(x.^2)), max(abs(x))); %#ok<SAGROW>
end
f = ct_figure(11, 5); tt = {'Single wires, 48 runs', 'Bundles of 32 wires, 27 runs'};
for k = 1:2
    subplot(1, 2, k); hold on; grid on;
    plot([-70 240], [-70 240], '-', 'color', P.grey, 'displayname', 'perfect agreement');
    g = {n == sets{k, 2} & ~vac, 'o', P.blue, 'in air'; n == sets{k, 2} & vac & ~fit, 's', P.aqua, 'in vacuum'; ...
         n == sets{k, 2} & fit, 'd', P.orange, 'in vacuum (used for the fit)'};
    for i = 1:3
        if ~any(g{i, 1}), continue; end
        plot(Tm(g{i, 1}), Tc(g{i, 1}), g{i, 2}, 'color', g{i, 3}, 'markerfacecolor', g{i, 3}, 'markersize', 5, 'displayname', g{i, 4});
    end
    axis([-70 240 -70 240]); xlabel(ct_lbl(['Measured conductor temperature [' deg 'C]']));
    ylabel(ct_lbl(['Calculated conductor temperature [' deg 'C]'])); title(tt{k}); ct_legend('northwest', 8);
end
ct_save_fig(f, fullfile(out, 'fig27_nasa_validation.png'));

%% 2. Permissible current and derating factor
N = [1 2 3 4 5 6 7 9 12 16 19 24 30 37]; parts = {'3051', '3057', '5856'}; I = nan(3, numel(N));
for i = 1:3
    w = ct_wire_find(parts{i}); c = ct_wire_to_cable(w, AMBIENT);
    for j = 1:numel(N), s = ct_bundle_ampacity(ct_bundle({c, N(j)}), w.temp_max_C, 1, AMBIENT, 1e-6); I(i, j) = s.currents(1); end
end
F = I ./ repmat(I(:, 1), 1, numel(N));
ct_write_csv(fullfile(out, 'bundle_ampacity_matlab.csv'), {'wires', 'I_3051_22AWG_PVC_A', 'I_3057_16AWG_PVC_A', 'I_5856_20AWG_PTFE_A', ...
    'factor_3051', 'factor_3057', 'factor_5856'}, num2cell([N; I; F]'));
L{end + 1} = sprintf('Permissible current per wire, all wires loaded, rated temperature, %g degC still air:', AMBIENT);
for j = 1:numel(N)
    L{end + 1} = sprintf('  %2d wires: 22 AWG PVC %5.2f A, 16 AWG PVC %5.2f A, 20 AWG PTFE %5.2f A, factor %.2f to %.2f', N(j), I(:, j), min(F(:, j)), max(F(:, j))); %#ok<SAGROW>
end
f = ct_figure(8, 5); hold on; grid on;
patch([N fliplr(N)], [min(F) fliplr(max(F))], P.orange, 'facealpha', 0.25, 'edgecolor', 'none', 'handlevisibility', 'off');
plot(N, F(1, :), '-', 'color', P.orange, 'linewidth', 2, 'displayname', 'model, all wires loaded');
plot([1:9 12 16 20], [1 .8 .7 .65 .6 .57 .54 .52 .5 .45 .41 .38], 'o', 'color', P.blue, 'markerfacecolor', P.blue, ...
     'markersize', 5, 'displayname', 'IEC 60364-5-52 (bunched cables)');
D = [2 5 .8; 6 15 .7; 16 30 .5];
for i = 1:3
    h = plot(D(i, 1:2) + [-.4 .4], D(i, [3 3]), '-', 'color', P.red, 'linewidth', 3, 'displayname', 'hook-up wire tables of distributors');
    if i > 1, set(h, 'handlevisibility', 'off'); end
end
x = linspace(1, 38, 100); plot(x, x.^(-1 / 3), '--', 'color', P.grey, 'displayname', 'rule of thumb: N^{-1/3}');
axis([0 38 0.2 1.05]); xlabel('Number of loaded wires in the bundle'); ylabel('Current per wire / current of a single wire');
title('Derating of bundled wires'); ct_legend('northeast', 8);
ct_save_fig(f, fullfile(out, 'fig28_bundle_derating.png'));

%% 3. Temperature field
w22 = ct_wire_to_cable(ct_wire_find('3051'), AMBIENT); w16 = ct_wire_to_cable(ct_wire_find('3057'), AMBIENT);
b1 = ct_bundle({w22, 19}); s1 = ct_bundle_ampacity(b1, 105, 1, AMBIENT);
b2 = ct_bundle([repmat({w16}, 1, 3), repmat({w22}, 1, 16)]); s2 = ct_bundle_steady(b2, [15 * ones(3, 1); 2 * ones(16, 1)], AMBIENT);
f = ct_figure(11, 5); clim = [55 105];
map = [255 255 204; 255 237 160; 254 217 118; 254 178 76; 253 141 60; 252 78 42; 227 26 28; 189 0 38; 128 0 38] / 255;
set(f, 'colormap', interp1(1:9, map, linspace(1, 9, 128)));
lim = 1.05e3 * max([max(max(abs(b1.P))) + max(b1.r), max(max(abs(b2.P))) + max(b2.r)]) * [-1 1 -1 1];
ax = subplot(1, 2, 1); ct_bundle_plot(ax, b1, s1, clim); axis(ax, lim);
title(ax, sprintf('19 x 22 AWG PVC, %.2f A each', s1.currents(1)));
ax = subplot(1, 2, 2); ct_bundle_plot(ax, b2, s2, clim); axis(ax, lim);
title(ax, '3 x 16 AWG at 15 A, 16 x 22 AWG at 2 A');
cb = colorbar('peer', ax); ylabel(cb, ct_lbl(['Temperature [' deg 'C]']));
ct_save_fig(f, fullfile(out, 'fig29_bundle_temperature_field.png'));
L{end + 1} = sprintf('19 x 22 AWG at %.2f A: conductors %.1f to %.1f degC, envelope %.1f degC', s1.currents(1), min(s1.T_conductor), max(s1.T_conductor), s1.T_envelope);
L{end + 1} = sprintf('3 x 16 AWG at 15 A + 16 x 22 AWG at 2 A: %.1f degC and %.1f to %.1f degC', max(s2.T_conductor), min(s2.T_conductor(4:end)), max(s2.T_conductor(4:end)));

%% 4. Heating after switching on
f = ct_figure(8, 5); hold on; grid on; col = {P.grey, P.blue, P.orange}; nn = [1 7 19]; tend = [300 1200 2400];
dur = [10 20 60 210 900 1200]; dts = [0.5 1 3 10 30 100];
for i = 1:3
    b = ct_bundle({w22, nn(i)}); I1 = I(1, N == nn(i)); t = 0; Th = AMBIENT; x = [];
    for k = find([0 10 30 90 300 1200] < tend(i))                        % time steps grow; the times below are up to 3 % too long
        r = ct_bundle_simulate(b, [I1 dur(k)], AMBIENT, 1, dts(k), x, 1e-4); x = r.T_end;
        t = [t; t(end) + r.t(2:end)]; Th = [Th; max(r.T_conductor(2:end, :), [], 2)]; %#ok<AGROW>
    end
    q = (Th - AMBIENT) / (105 - AMBIENT);
    semilogx(max(t, 1), Th, '-', 'color', col{i}, 'linewidth', 2, 'displayname', sprintf('%d wire(s), %.2f A each', nn(i), I1));
    k63 = find(q >= 1 - exp(-1), 1); k90 = find(q >= 0.9, 1); at = @(k, v) interp1(q(k - 1:k), t(k - 1:k), v);
    L{end + 1} = sprintf('%2d x 22 AWG at %.2f A: %.0f s to 63 %%, %.0f s to 90 %% of the final rise', nn(i), I1, at(k63, 1 - exp(-1)), at(k90, 0.9)); %#ok<SAGROW>
end
set(gca, 'xscale', 'log', 'xlim', [2 2400]); xlabel('Time after switching on [s]'); ylabel(ct_lbl(['Hottest conductor [' deg 'C]']));
title(ct_lbl(['Heating to 105 ' deg 'C at the permissible current, 22 AWG PVC'])); ct_legend('southeast', 8);
ct_save_fig(f, fullfile(out, 'fig30_heating.png'));

fid = fopen(fullfile(out, 'summary.txt'), 'w'); fprintf(fid, '%s\n', L{:}); fclose(fid); fprintf('%s\n', L{:});
fprintf('done in %.0f s, results in %s\n', toc(t0), out); warning(ws0);
