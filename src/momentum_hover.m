function out = momentum_hover(W_kg, R, h, opt)
%MOMENTUM_HOVER  Simple momentum theory for a rotor in hover (Leishman 2006, ch. 2).
%   out = momentum_hover(W_kg, R, h, opt)
%   W_kg : aircraft mass in kg (thrust = weight)
%   R    : rotor radius in m
%   h    : altitude in m
%   opt  : struct with fields (all optional)
%          Vtip  tip speed in m/s          (default 220)
%          kappa induced power factor      (default 1.15)
%          sigma rotor solidity            (default 0.08)
%          Cd0   profile drag coefficient  (default 0.01)
%   All outputs are in SI units: m/s, W, N/m^2, N/W.
if nargin < 4, opt = struct(); end
Vtip  = getopt(opt, 'Vtip', 220);
kappa = getopt(opt, 'kappa', 1.15);
sigma = getopt(opt, 'sigma', 0.08);
Cd0   = getopt(opt, 'Cd0', 0.01);

g   = 9.80665;
rho = isa_atmosphere(h);
T   = W_kg .* g;                         % N
A   = pi .* R.^2;                        % m^2
vi  = sqrt(T ./ (2 .* rho .* A));        % m/s   (induced velocity at the disk)
Pid = T .* vi;                           % W     (ideal induced power)
CT  = T ./ (rho .* A .* Vtip.^2);
CPid = CT.^1.5 ./ sqrt(2);
CP  = kappa .* CPid + sigma .* Cd0 ./ 8; % modified momentum theory
P   = CP .* rho .* A .* Vtip.^3;         % W     (total power, induced + profile)

out = struct('T', T, 'A', A, 'rho', rho, 'vi', vi, 'P_ideal', Pid, 'P', P, ...
             'CT', CT, 'CP_ideal', CPid, 'CP', CP, 'FM', CPid ./ CP, ...
             'DL', T ./ A, 'PL_ideal', T ./ Pid, 'PL', T ./ P, ...
             'lambda', vi ./ Vtip);
end

function v = getopt(s, name, default)
if isfield(s, name), v = s.(name); else, v = default; end
end
