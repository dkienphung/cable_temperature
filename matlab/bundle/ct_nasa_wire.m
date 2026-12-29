function c = ct_nasa_wire(d, name, emissivity)
%CT_NASA_WIRE  Wire of the NASA tests (d = ct_json('bundle_tests_nasa.json')), name e.g. '20 XL-ETFE'.
f = fieldnames(d.wires); key = regexprep(name, '[^0-9A-Za-z]', '');
w = d.wires.(f{find(cellfun(@(x) ~isempty(strfind(regexprep(x, '[^0-9A-Za-z]', ''), key)), f), 1)}); %#ok<STREMP>
if nargin < 3, emissivity = w.emissivity; end
m = ct_material_constant(name, 1700, 1500, w.k); t = (w.wire_diameter_mm - w.conductor_diameter_mm) / 4e3;
c = ct_cable('name', name, 'conductor_diameter', w.conductor_diameter_mm / 1e3, 'insulation_thickness', t, 'jacket_thickness', t, ...
    'effective_cross_section', 1, 'resistivity_T0', w.r20, 'alpha', w.alpha, 'insulation_material', m, 'jacket_material', m, ...
    'emissivity', emissivity, 'max_continuous_temperature', 1000);
end
