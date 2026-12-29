function r = ct_simulate(m, current, ambient, t_end, T_init, dt, record_every)
%CT_SIMULATE  Transient / dynamic simulation with the paper's implicit FDM + TDMA (Eqs. 3-27).
%   r = ct_simulate(m, current, ambient, t_end, T_init, dt, record_every)
%   current / ambient : scalar, function handle f(t) or [value duration] step table
%   ambient = [] -> cable.ambient_temperature;  t_end = [] -> length of the step table
%   T_init  = [] -> uniform ambient;  dt = [] -> m.opt.dt
%   Joule source, properties and radiation at time level j; convection implicit (Eq. 27);
%   the current of a step is evaluated at mid-step, the ambient at the end of the step.
%   Time steps are split at the breakpoints of step tables and the last step ends exactly at t_end,
%   so step changes need not be multiples of dt.  A function handle is only sampled: use a step
%   table for pulses, or a small dt.  Reported heat terms are averages over the recorded step.
%   Output r: t, T (nt x n), I, Ta, joule, p_conv, p_rad, stored [W/m], probes, x.
if nargin < 3 || isempty(ambient), ambient = m.cable.ambient_temperature; end
if nargin < 6 || isempty(dt), dt = m.opt.dt; end
if nargin < 7 || isempty(record_every), record_every = 1; end
[If, t_tab, eI] = ct_profile(current);
[Taf, ~, eA] = ct_profile(ambient);
breaks = unique([eI, eA]);
if nargin < 4 || isempty(t_end)
    if isempty(t_tab), error('ct_simulate:t_end', 't_end required'); end
    t_end = t_tab;
end
nsteps = ceil(t_end / dt - 1e-9);
tol = 1e-9 * dt;
if ~isempty(eI)
    dur = diff(eI); short = dur(dur < dt * (1 - 1e-9) & eI(1:end - 1) < t_end);
    if ~isempty(short)
        warning('ct_simulate:shortStep', ['current step(s) of %g s are shorter than the time step dt = %g s and are ' ...
                'resolved with a single implicit step; use a smaller dt for accurate peak temperatures'], min(short), dt);
    end
end
check_sampling = isa(current, 'function_handle');
if nargin < 5 || isempty(T_init), T = Taf(0) * ones(1, m.n);
elseif isscalar(T_init), T = T_init * ones(1, m.n);
else, T = T_init(:)';
end
nrec = floor(nsteps / record_every) + 2;
r.t = nan(nrec, 1); r.T = nan(nrec, m.n); r.I = nan(nrec, 1); r.Ta = nan(nrec, 1);
r.joule = nan(nrec, 1); r.p_conv = nan(nrec, 1); r.p_rad = nan(nrec, 1); r.stored = nan(nrec, 1);
k = 1; r.t(1) = 0; r.T(1, :) = T; r.I(1) = If(0); r.Ta(1) = Taf(0);
T_low = T; T_high = T; time_above = 0;
for j = 1:nsteps
    t0 = (j - 1) * dt; t1 = j * dt; H = dt;
    if t1 > t_end + tol, t1 = t_end; H = t1 - t0; end
    e = [t0, breaks(breaks > t0 + tol & breaks < t1 - tol), t1];
    qj = 0; qc = 0; qr = 0; st = 0;
    for i = 1:numel(e) - 1
        if numel(e) == 2, hs = H; else, hs = e(i + 1) - e(i); end      % length of this (sub-)step
        w = hs / H;
        I = If(e(i) + 0.5 * hs);
        if isempty(eA), Ta = Taf(e(i + 1)); else, Ta = Taf(e(i) + 0.5 * hs); end
        [a, b, cc, d, C, q, h, prad] = ct_coefficients(m, T, I, Ta, hs);
        Tn = ct_tdma(a, b, cc, d);
        if strcmp(m.opt.radiation, 'linearized')
            [~, s] = ct_surface_rad(m, T(end), Ta);
            prad = prad + s * (Tn(end) - T(end));
        end
        qj = qj + w * sum(q); qc = qc + w * h * m.p_out * (Tn(end) - Ta); qr = qr + w * prad;
        st = st + sum(C .* (Tn - T)) / H;
        T = Tn;
        T_low = min(T_low, T); T_high = max(T_high, T);
        if T(1) > m.cable.max_continuous_temperature, time_above = time_above + hs; end
    end
    if check_sampling
        s = [If(t0 + 1e-6 * H), If(t0 + 0.25 * H), If(t0 + 0.5 * H), If(t0 + 0.75 * H), If(t0 + (1 - 1e-6) * H)];
        if max(s) - min(s) > 0.1 * max(abs(s))
            warning('ct_simulate:sampling', ['the current changes within a time step (t = %g-%g s, dt = %g s) and is only ' ...
                    'sampled at mid-step; use a step table [I duration; ...] or a smaller dt'], t0, t1, dt);
            check_sampling = false;
        end
    end
    if mod(j, record_every) == 0 || j == nsteps
        k = k + 1;
        r.t(k) = t1; r.T(k, :) = T; r.I(k) = I; r.Ta(k) = Ta;
        r.joule(k) = qj; r.p_conv(k) = qc; r.p_rad(k) = qr; r.stored(k) = st;
    end
end
ct_check_temperatures(m, T_low, T_high, time_above);
f = {'t', 'T', 'I', 'Ta', 'joule', 'p_conv', 'p_rad', 'stored'};
for i = 1:numel(f), r.(f{i}) = r.(f{i})(1:k, :); end
r.probes = m.probes; r.x = m.x;
end
