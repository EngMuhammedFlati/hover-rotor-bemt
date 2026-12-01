function out = bemt_hover(rotor, theta0)
%BEMT_HOVER  Blade element momentum theory for a rotor in hover (Leishman 2006, sec. 3.5).
%   out = bemt_hover(rotor, theta0)
%   theta0 : collective pitch in rad (pitch at r = 0 for linear twist)
%   rotor  : struct with fields
%       Nb        number of blades
%       sigma     solidity Nb*c/(pi*R) (constant chord)
%       a0        lift curve slope per rad          (default 2*pi)
%       twist     linear twist in rad (tip minus root over r = 0..1)  (default 0)
%       theta_fun optional handle theta(r, theta0); overrides twist
%       Cd        [d0 d1 d2]: Cd = d0 + d1*alpha + d2*alpha^2  (default [0.01 0 0])
%       tipLoss   true to use the Prandtl tip loss factor        (default true)
%       r0        root cutout as a fraction of R                 (default 0)
%       N         number of blade elements (equal width, midpoint rule) (default 200)
%   Nondimensional: r = y/R, lambda = v/(Omega R). Inflow in each annulus:
%       lambda = sigma*a0/(16F) * ( sqrt(1 + 32*F*theta*r/(sigma*a0)) - 1 )
%       F      = (2/pi) acos(exp(-f)),  f = (Nb/2)(1 - r)/lambda
r0    = gf(rotor, 'r0', 0);
N     = gf(rotor, 'N', 200);
a0    = gf(rotor, 'a0', 2*pi);
sig   = rotor.sigma;
Nb    = rotor.Nb;
cd    = gf(rotor, 'Cd', [0.01 0 0]);
tipL  = gf(rotor, 'tipLoss', true);

edges = linspace(r0, 1, N + 1);
r  = 0.5 * (edges(1:end-1) + edges(2:end));
dr = diff(edges);
if isfield(rotor, 'theta_fun')
    th = rotor.theta_fun(r, theta0);
else
    th = theta0 + gf(rotor, 'twist', 0) .* r;
end

F = ones(size(r));
nit = 0; res = 0;
for nit = 1:500
    arg = 1 + 32 .* F .* th .* r ./ (sig * a0);
    if any(arg < 0)
        error('bemt_hover:negativeLift', 'Pitch too negative for the hover inflow equation.');
    end
    lam = sig * a0 ./ (16 .* F) .* (sqrt(arg) - 1);
    if ~tipL, break; end
    Fnew = ones(size(r));
    pos = lam > 0;
    f = 0.5 * Nb .* (1 - r(pos)) ./ lam(pos);
    Fnew(pos) = (2 / pi) .* acos(exp(-f));
    Fnew = max(Fnew, 1e-6);                 % F -> 0 at the tip
    res = max(abs(Fnew - F));
    F = Fnew;
    if res < 1e-13, break; end
end

phi   = lam ./ r;                           % inflow angle (small angle)
alpha = th - phi;                           % effective angle of attack, rad
Cl    = a0 .* alpha;
Cd    = cd(1) + cd(2) .* alpha + cd(3) .* alpha.^2;

dCT    = 4 .* F .* lam.^2 .* r .* dr;                % momentum side
dCT_be = 0.5 .* sig .* a0 .* (th .* r.^2 - lam .* r) .* dr;   % blade element side
dCPi   = lam .* dCT;
dCP0   = 0.5 .* sig .* Cd .* r.^3 .* dr;

CT = sum(dCT); CPi = sum(dCPi); CP0 = sum(dCP0); CP = CPi + CP0;
CPid = max(CT, 0).^1.5 ./ sqrt(2);

out = struct('r', r, 'dr', dr, 'theta', th, 'lambda', lam, 'F', F, 'alpha', alpha, ...
             'Cl', Cl, 'Cd', Cd, 'CT', CT, 'CT_bladeElement', sum(dCT_be), ...
             'CPi', CPi, 'CP0', CP0, 'CP', CP, 'FM', CPid ./ CP, ...
             'kappa', CPi ./ CPid, 'CT_over_sigma', CT ./ sig, ...
             'iterations', nit, 'F_residual', res);
end

function v = gf(s, name, default)
if isfield(s, name), v = s.(name); else, v = default; end
end
