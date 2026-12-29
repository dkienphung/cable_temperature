function key = ct_cache_key(settings)
%CT_CACHE_KEY  Text key of a cached result: the settings plus name, size and date of every code
%   and data file it depends on.  A cached result may be reused only if the keys are identical.
key = '';
fn = sort(fieldnames(settings));
for i = 1:numel(fn)
    v = settings.(fn{i});
    if ~ischar(v), v = mat2str(double(v), 17); end
    key = [key sprintf('%s=%s;', fn{i}, v)]; %#ok<AGROW>
end
root = ct_root();
where = {'', 'core', 'heat', 'wires', 'util', 'data'};
for i = 1:numel(where)
    d = dir(fullfile(root, where{i}));
    for j = 1:numel(d)
        if d(j).isdir || strcmp(d(j).name, 'octave-workspace'), continue; end
        key = [key sprintf('%s/%s:%d:%.6f;', where{i}, d(j).name, d(j).bytes, d(j).datenum)]; %#ok<AGROW>
    end
end
end
