function T = ct_steady_state(m, I, Ta, T_guess)
%CT_STEADY_STATE  Steady-state node temperatures [degC] (row vector) for the current I.
%   Warns if they leave the range of the material data or exceed the rating (ct_check_temperatures).
if nargin < 3, Ta = []; end
if nargin < 4, T_guess = []; end
T = ct_solve_steady(m, I, Ta, T_guess);
ct_check_temperatures(m, T, T);
end
