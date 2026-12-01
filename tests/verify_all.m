function results = verify_all()
%VERIFY_ALL  Code verification for the hover momentum / BEMT code.
%   Each test compares the code with an exact answer. Run from hover_project:
%       matlab -batch "addpath('src','tests'); verify_all"
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(fullfile(root, 'src'));
outdir = fullfile(root, 'results', 'verification');
if ~exist(outdir, 'dir'), mkdir(outdir); end

R = {};   % rows: {id, test, value, reference, error, tolerance, pass}

%% V1  ISA density against the standard table (ICAO, 4 significant digits)
h   = [0 1000 2000 3000 4000];
ref = [1.2250 1.11166 1.00655 0.90925 0.81935];   % US Standard Atmosphere 1976, geometric altitude
rho = isa_atmosphere(h);
for k = 1:numel(h)
    e = abs(rho(k) - ref(k));
    R(end+1, :) = {'V1', sprintf('ISA density at %d m (kg/m^3)', h(k)), rho(k), ref(k), e, 1e-5, e < 1e-5}; %#ok<AGROW>
end

%% V2  Momentum theory against a hand calculation (27,500 kg, R = 10 m, sea level)
m = momentum_hover(27500, 10, 0, struct('Vtip', 220, 'kappa', 1, 'sigma', 0, 'Cd0', 0));
T  = 27500 * 9.80665;  A = pi * 100;  vi = sqrt(T / (2 * 1.225 * A));
chk = {'thrust T (N)', m.T, T; 'disk area A (m^2)', m.A, A; 'induced velocity v_i (m/s)', m.vi, vi; ...
       'ideal power (W)', m.P_ideal, T * vi; 'figure of merit, ideal rotor', m.FM, 1; ...
       'power from C_P equals T v_i (W)', m.P, T * vi};
for k = 1:size(chk, 1)
    e = abs(chk{k, 2} - chk{k, 3}) / abs(chk{k, 3});
    R(end+1, :) = {'V2', chk{k, 1}, chk{k, 2}, chk{k, 3}, e, 1e-4, e < 1e-4}; %#ok<AGROW>
end

%% V3  BEMT with ideal twist, no drag, no tip loss = momentum theory exactly
rot = struct('Nb', 4, 'sigma', 0.08, 'a0', 2*pi, 'Cd', [0 0 0], 'tipLoss', false, 'N', 50, ...
             'theta_fun', @(r, t) t ./ r);
b = bemt_hover(rot, 0.12);                 % theta_tip = 0.12 rad
lam = rot.sigma * rot.a0 / 16 * (sqrt(1 + 32 * 0.12 / (rot.sigma * rot.a0)) - 1);
chk = {'uniform inflow, max |lambda - exact|', max(abs(b.lambda - lam)), 0; ...
       'C_T = 2 lambda^2', b.CT, 2 * lam^2; ...
       'C_P = C_T^1.5 / sqrt(2)', b.CP, b.CT^1.5 / sqrt(2); ...
       'figure of merit = 1', b.FM, 1; ...
       'C_T blade element = C_T momentum', b.CT_bladeElement, b.CT};
for k = 1:size(chk, 1)
    e = abs(chk{k, 2} - chk{k, 3}) / max(abs(chk{k, 3}), lam);
    R(end+1, :) = {'V3', chk{k, 1}, chk{k, 2}, chk{k, 3}, e, 1e-12, e < 1e-12}; %#ok<AGROW>
end

%% V4  Linear twist, no tip loss: exact inflow lambda(r) and grid convergence
sig = 0.08; a0 = 2*pi; th0 = 0.20; tw = -0.14;          % about 11.5 deg root, -8 deg twist
lamx = @(r) sig * a0 / 16 * (sqrt(1 + 32 * (th0 + tw .* r) .* r ./ (sig * a0)) - 1);
CTx  = integral(@(r) 4 .* lamx(r).^2 .* r, 0, 1, 'AbsTol', 1e-15, 'RelTol', 1e-13);
CPix = integral(@(r) 4 .* lamx(r).^3 .* r, 0, 1, 'AbsTol', 1e-15, 'RelTol', 1e-13);
CP0x = integral(@(r) 0.5 * sig * 0.01 .* r.^3, 0, 1);
Ns = [10 20 40 80 160 320 640];
rot = struct('Nb', 4, 'sigma', sig, 'a0', a0, 'twist', tw, 'Cd', [0.01 0 0], 'tipLoss', false);
errCT = zeros(size(Ns)); errCP = errCT; CTn = errCT; CPn = errCT;
for k = 1:numel(Ns)
    rot.N = Ns(k);
    b = bemt_hover(rot, th0);
    CTn(k) = b.CT; CPn(k) = b.CP;
    errCT(k) = abs(b.CT - CTx) / CTx;
    errCP(k) = abs(b.CP - (CPix + CP0x)) / (CPix + CP0x);
    if k == 1
        e = max(abs(b.lambda - lamx(b.r)));
        R(end+1, :) = {'V4', 'linear twist: max |lambda - exact| at the element centres', e, 0, e, 1e-14, e < 1e-14}; %#ok<AGROW>
    end
end
pCT = log(errCT(1:end-1) ./ errCT(2:end)) / log(2);
pCP = log(errCP(1:end-1) ./ errCP(2:end)) / log(2);
R(end+1, :) = {'V4', 'observed order of C_T (finest pair)', pCT(end), 2, abs(pCT(end) - 2), 0.05, abs(pCT(end) - 2) < 0.05};
R(end+1, :) = {'V4', 'observed order of C_P (finest pair)', pCP(end), 2, abs(pCP(end) - 2), 0.05, abs(pCP(end) - 2) < 0.05};

% Celik GCI on N = 40, 80, 160 (r = 2), checked against the true error of the fine grid
f3 = CTn(3); f2 = CTn(4); f1 = CTn(5);
p  = log(abs((f3 - f2) / (f2 - f1))) / log(2);
gci = 1.25 * abs((f1 - f2) / f1) / (2^p - 1);
R(end+1, :) = {'V4', 'GCI of C_T, N = 40/80/160: Celik p', p, 2, abs(p - 2), 0.05, abs(p - 2) < 0.05};
R(end+1, :) = {'V4', 'GCI band covers the true error of N = 160', gci, errCT(5), NaN, NaN, gci >= errCT(5)};

%% V5  Tip loss: momentum and blade element sides agree, solver converges
rot = struct('Nb', 4, 'sigma', 0.08, 'a0', 2*pi, 'twist', -0.14, 'Cd', [0.01 0 0], ...
             'tipLoss', true, 'N', 400);
b = bemt_hover(rot, 0.20);
e = abs(b.CT - b.CT_bladeElement) / b.CT;
R(end+1, :) = {'V5', 'tip loss: C_T momentum = C_T blade element', b.CT, b.CT_bladeElement, e, 1e-10, e < 1e-10};
R(end+1, :) = {'V5', 'tip loss: fixed-point residual of F', b.F_residual, 0, b.F_residual, 1e-12, b.F_residual < 1e-12};
R(end+1, :) = {'V5', 'tip loss lowers C_T at the same pitch', b.CT, CTx, NaN, NaN, b.CT < CTx};
rotU = rot; rotU.twist = 0;
bU = bemt_hover(rotU, fzero(@(t) bemt_hover(rotU, t).CT - b.CT, 0.15));    % untwisted, same C_T
R(end+1, :) = {'V5', 'kappa > 1 for the twisted rotor', b.kappa, 1, NaN, NaN, b.kappa > 1};
R(end+1, :) = {'V5', 'untwisted rotor has larger kappa at the same C_T', bU.kappa, b.kappa, NaN, NaN, bU.kappa > b.kappa};

%% V6  Tip loss vanishes as Nb -> infinity at fixed solidity
Nbs = [2 4 8 16 64 256 1024];
CTnb = zeros(size(Nbs));
for k = 1:numel(Nbs)
    rot.Nb = Nbs(k); rot.N = 4000;
    CTnb(k) = bemt_hover(rot, 0.20).CT;
end
rot.tipLoss = false; CTinf = bemt_hover(rot, 0.20).CT;
e = abs(CTnb(end) - CTinf) / CTinf;
R(end+1, :) = {'V6', 'C_T with 1024 blades vs no tip loss', CTnb(end), CTinf, e, 2e-3, e < 2e-3};
R(end+1, :) = {'V6', 'C_T rises monotonically with Nb', NaN, NaN, NaN, NaN, all(diff(CTnb) > 0)};

%% Output table and plots
results = cell2table(R, 'VariableNames', {'id', 'test', 'value', 'reference', 'rel_error', 'tolerance', 'pass'});
writetable(results, fullfile(outdir, 'verification_results.csv'));
fprintf('\n%-4s %-62s %14s %14s %10s %s\n', 'id', 'test', 'value', 'reference', 'error', 'result');
for k = 1:height(results)
    pf = 'FAIL'; if results.pass(k), pf = 'pass'; end
    fprintf('%-4s %-62s %14.6g %14.6g %10.2e %s\n', results.id{k}, results.test{k}, ...
            results.value(k), results.reference(k), results.rel_error(k), pf);
end
fprintf('\n%d of %d tests passed\n', sum(results.pass), height(results));

% Data for the plots (also used by plot_verification.py)
writetable(table(Ns(:), CTn(:), CPn(:), errCT(:), errCP(:), 'VariableNames', ...
    {'N', 'CT', 'CP', 'relerr_CT', 'relerr_CP'}), fullfile(outdir, 'grid_convergence.csv'));
rot = struct('Nb', 4, 'sigma', 0.08, 'a0', 2*pi, 'twist', -0.14, 'Cd', [0.01 0 0], 'tipLoss', false, 'N', 20);
b = bemt_hover(rot, 0.20);
writetable(table(b.r(:), b.lambda(:), lamx(b.r(:)), 'VariableNames', {'r', 'lambda_code', 'lambda_exact'}), ...
    fullfile(outdir, 'inflow_linear_twist.csv'));
rot.tipLoss = true; rot.N = 400; Ft = table();
for nb = [2 4 8]
    rot.Nb = nb; b = bemt_hover(rot, 0.20);
    Ft = [Ft; table(repmat(nb, numel(b.r), 1), b.r(:), b.F(:), b.lambda(:), 'VariableNames', {'Nb', 'r', 'F', 'lambda'})]; %#ok<AGROW>
end
writetable(Ft, fullfile(outdir, 'tip_loss_factor.csv'));
if ~usejava('desktop'), return; end    % batch mode: plots are drawn by plot_verification.py

fig = figure('Visible', 'off', 'Position', [100 100 1300 420]);
subplot(1, 3, 1);
loglog(Ns, errCT, 'o-', Ns, errCP, 's-', 'LineWidth', 1.3); hold on;
loglog(Ns, errCT(1) * (Ns / Ns(1)).^-2, 'k--');
grid on; xlabel('number of blade elements N'); ylabel('relative error');
legend('C_T', 'C_P', 'slope -2', 'Location', 'southwest');
title('V4: grid convergence (linear twist)');

subplot(1, 3, 2);
rot = struct('Nb', 4, 'sigma', 0.08, 'a0', 2*pi, 'twist', -0.14, 'Cd', [0.01 0 0], 'tipLoss', false, 'N', 20);
b = bemt_hover(rot, 0.20); rr = linspace(0, 1, 400);
plot(rr, lamx(rr), 'k-', b.r, b.lambda, 'o', 'LineWidth', 1.3); grid on;
xlabel('r = y/R'); ylabel('\lambda'); legend('exact', 'code, N = 20', 'Location', 'northwest');
title('V4: inflow, code vs exact');

subplot(1, 3, 3);
rot.tipLoss = true; rot.N = 400;
for nb = [2 4 8]
    rot.Nb = nb; b = bemt_hover(rot, 0.20);
    plot(b.r, b.F, 'LineWidth', 1.3); hold on;
end
grid on; ylim([0 1.05]); xlabel('r = y/R'); ylabel('Prandtl factor F');
legend('N_b = 2', 'N_b = 4', 'N_b = 8', 'Location', 'southwest');
title('V5/V6: tip loss factor');
exportgraphics(fig, fullfile(outdir, 'verification.png'), 'Resolution', 200);
close(fig);
end
