function o = ct_bundle_options(varargin)
%CT_BUNDLE_OPTIONS  Options of the bundle model (defaults as in Python, see docs/BUNDLES.md).
%   contact_ratio  0.002     half-width of the contact strip / wire radius (the only fitted parameter)
%   convection     'morgan'  | 'churchill_chu' | 'ieee738' | 'paper'
%   elevation      []        [] -> elevation of the first wire;  air_speed, air_angle as in ct_options
%   vacuum         false     no convection and no gas conduction in the gaps
%   dt             10        default time step of ct_bundle_simulate [s]
%   radial_cells   [2 5]     cells in insulation and jacket; the jacket cells become finer outwards (radial_growth)
%   angular_step   10        largest angular cell [deg]; cells grow by angular_growth away from a contact
%   gap_points     12        integration points on each side of a contact
%   convection_scale, radiation_scale, gap_gas_scale : sensitivity multipliers
o = struct('contact_ratio', 0.002, 'convection', 'morgan', 'elevation', [], 'air_speed', 0, 'air_angle', 90, ...
    'vacuum', false, 'dt', 10, 'radial_cells', [2 5], 'radial_growth', 1.9, 'angular_step', 10, ...
    'angular_growth', 1.7, 'gap_points', 12, 'convection_scale', 1, 'radiation_scale', 1, 'gap_gas_scale', 1);
o = ct_set_options(o, varargin{:});
end
