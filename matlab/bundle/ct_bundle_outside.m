function [U, qr, sr, h, Tenv, Ts] = ct_bundle_outside(b, T, Ta)
%CT_BUNDLE_OUTSIDE  Heat loss of the envelope pieces: convective conductance U [W/(m K)], radiated power qr [W/m] and
%   its slope sr; h [W/(m2 K)], mean envelope temperature Tenv, wire surface temperatures Ts.
c = ct_const(); o = b.opt; e = b.env;
Ts = sum(e.wt .* reshape(T(e.nodes), size(e.nodes)), 2); Tenv = sum(e.dl .* Ts) / b.perimeter;
if o.vacuum
    U = zeros(size(Ts)); h = 0;
else
    [~, k] = ct_air_props(0.5 * (Ts + Ta)); k = o.gap_gas_scale * k;
    for it = 1:30                               % h depends on the mean envelope temperature
        h = o.convection_scale * ct_h_surface(Tenv, Ta, b.equivalent_diameter, b.elevation, o.convection, o.air_speed, o.air_angle);
        U = 1 ./ (e.depth ./ k + 1 / max(h, 1e-6));
        new = Ta + sum(e.dl .* U .* (Ts - Ta)) / max(h, 1e-6) / b.perimeter;
        if abs(new - Tenv) < 1e-10, break; end
        Tenv = new;
    end
end
U = U .* e.dl; K = Ts + c.KELVIN; q = o.radiation_scale * e.eps * c.SIGMA .* e.dl;
qr = q .* (K.^4 - (Ta + c.KELVIN)^4); sr = 4 * q .* K.^3;
end
