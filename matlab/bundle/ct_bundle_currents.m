function I = ct_bundle_currents(b, I)
%CT_BUNDLE_CURRENTS  One value per wire (n x 1) from a scalar or a vector.
if numel(I) == 1, I = I * ones(b.n, 1); end
if numel(I) ~= b.n, error('ct_bundle:currents', '%d currents expected (one per wire), got %d', b.n, numel(I)); end
I = I(:);
end
