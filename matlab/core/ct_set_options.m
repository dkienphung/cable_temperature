function o = ct_set_options(o, varargin)
%CT_SET_OPTIONS  Set name/value options in an options struct; unknown names and invalid values are errors.
if mod(numel(varargin), 2) ~= 0, error('ct_options:pairs', 'options must be given as name, value pairs'); end
for i = 1:2:numel(varargin)
    if ~ischar(varargin{i}) || ~isfield(o, varargin{i})
        error('ct_options:field', 'unknown option %s (valid options: %s)', num2str(varargin{i}), strjoin(fieldnames(o)', ', '));
    end
    o.(varargin{i}) = varargin{i + 1};
end
check(o, 'convection', {'ieee738', 'paper', 'churchill_chu', 'morgan'});
check(o, 'radiation', {'explicit', 'linearized'});
check(o, 'joule_area', {'effective', 'geometric'});
check(o, 'face_k', {'mean', 'left'});
end

function check(o, name, allowed)
if isfield(o, name) && ~any(strcmp(o.(name), allowed))
    error('ct_options:value', '%s must be one of: %s', name, strjoin(allowed, ', '));
end
end
