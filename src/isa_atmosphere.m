function [rho, T, p, a] = isa_atmosphere(h)
%ISA_ATMOSPHERE  International Standard Atmosphere, troposphere (0 to 11 km).
%   [rho, T, p, a] = isa_atmosphere(h)
%   h   : geometric altitude in m (scalar or array); converted to geopotential altitude
%   rho : density in kg/m^3,  T : temperature in K,  p : pressure in Pa,  a : speed of sound in m/s
if any(h(:) < 0 | h(:) > 11000)
    error('isa_atmosphere:range', 'Altitude must be between 0 and 11000 m.');
end
T0 = 288.15; p0 = 101325; L = 0.0065; g = 9.80665; R = 287.05287; gam = 1.4;
H   = 6356766 .* h ./ (6356766 + h);     % geopotential altitude, m
T   = T0 - L .* H;
p   = p0 .* (T ./ T0) .^ (g / (L * R));
rho = p ./ (R .* T);
a   = sqrt(gam * R .* T);
end
