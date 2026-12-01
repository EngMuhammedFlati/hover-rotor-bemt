function chapter4_redo()
%CHAPTER4_REDO  Parametric hover study (redo of graduation project chapter 4) with realistic inputs.
%   Mass 27,000-31,000 kg, altitude 0-4 km (as in the original project).
%   Rotor radius 9-12 m (the original used R = 1.5-3 m, i.e. disk area 7-28 m^2, far too small).
%   Full-scale airfoil: a0 = 5.75 /rad, Cd = 0.009 + 0.3 alpha^2 (Knight & Hefner 1937, TN-626 p. 24-25).
%   Stall limit: blade angle of attack 14 deg (TN-626 p. 22-23).
%   Baseline rotor (a typical heavy-lift layout, not a specific aircraft):
%       Nb = 5, c = 0.85 m (sigma = 0.123), R = 11 m, linear twist -10 deg, root cutout 0.15 R, tip speed 220 m/s.
%   Run from hover_project:  matlab -batch "addpath('src','studies'); chapter4_redo"
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(fullfile(root, 'src'));
out = fullfile(root, 'results', 'chapter4');
if ~exist(out, 'dir'), mkdir(out); end

g = 9.80665; Vtip = 220; ALPHA_STALL = 14;
base = struct('Nb', 5, 'c', 0.85, 'R', 11, 'a0', 5.75, 'twist', deg2rad(-10), ...
              'Cd', [0.009 0 0.3], 'tipLoss', true, 'r0', 0.15, 'N', 200);

%% A. Momentum theory, realistic radius
Rs = linspace(9, 12, 31)'; hs = [0 1000 2000 3000 4000]; Ws = 27000:1000:31000;
T = table();
for h = hs
    for W = Ws
        m = momentum_hover(W, Rs, h, struct('Vtip', Vtip, 'kappa', 1, 'sigma', 0, 'Cd0', 0));
        T = [T; table(repmat(W, numel(Rs), 1), repmat(h, numel(Rs), 1), Rs, m.A, m.vi, m.P_ideal / 1e6, ...
             m.DL, m.PL_ideal, m.CT, 'VariableNames', ...
             {'mass_kg', 'h_m', 'R_m', 'A_m2', 'vi_ms', 'Pideal_MW', 'DL_Nm2', 'PLideal_NW', 'CT'})]; %#ok<AGROW>
    end
end
writetable(T, fullfile(out, 'A_momentum.csv'));
% the original project's disk area for comparison (R = 1.5 and 3 m, sea level, 27,500 kg)
mo = momentum_hover(27500, [1.5 3], 0, struct('Vtip', Vtip, 'kappa', 1, 'sigma', 0, 'Cd0', 0));
fprintf('Original disk areas 7.1 / 28.3 m^2: vi = %.1f / %.1f m/s, ideal power = %.1f / %.1f MW\n', ...
        mo.vi, mo.P_ideal / 1e6);

%% B. BEMT sweeps of blade number and chord: C_T(theta_75), C_P(C_T), FM(C_T)
th75 = deg2rad(3:0.25:18)';
S = table();
cases = {'Nb', [3 4 5 6 7]; 'c', [0.65 0.75 0.85 0.95 1.05]; 'R', [9 10 11 12]};
for k = 1:size(cases, 1)
    for v = cases{k, 2}
        rot = base; rot.(cases{k, 1}) = v;
        rot.sigma = rot.Nb * rot.c / (pi * rot.R);
        for j = 1:numel(th75)
            b = bemt_hover(rot, th75(j) - 0.75 * rot.twist);
            S = [S; table(string(cases{k, 1}), v, rot.sigma, rad2deg(th75(j)), b.CT, b.CP, b.FM, ...
                 b.CT_over_sigma, rad2deg(max(b.alpha)), rad2deg(max(b.alpha)) <= ALPHA_STALL, ...
                 'VariableNames', {'sweep', 'value', 'sigma', 'theta75_deg', 'CT', 'CP', 'FM', ...
                 'CT_over_sigma', 'alphaMax_deg', 'below_stall'})]; %#ok<AGROW>
        end
    end
end
writetable(S, fullfile(out, 'B_bemt_sweeps.csv'));

%% C. Hover design points: power to hover vs radius, altitude and mass (BEMT, baseline Nb and c)
Dp = table();
for R = [9 10 11 12]
    rot = base; rot.R = R; rot.sigma = rot.Nb * rot.c / (pi * R);
    for h = hs
        for W = [27000 27500 29000 31000]
            rho = isa_atmosphere(h);
            CTreq = W * g / (rho * pi * R^2 * Vtip^2);
            f = @(t) bemt_hover(rot, t - 0.75 * rot.twist).CT - CTreq;
            if f(deg2rad(30)) < 0                  % cannot reach the thrust even at 30 deg pitch
                t = deg2rad(30);
            else
                t = fzero(f, deg2rad([3 30]));
            end
            b = bemt_hover(rot, t - 0.75 * rot.twist);
            P = b.CP * rho * pi * R^2 * Vtip^3;
            m = momentum_hover(W, R, h, struct('Vtip', Vtip, 'kappa', 1, 'sigma', 0, 'Cd0', 0));
            Dp = [Dp; table(R, rot.sigma, h, W, rho, CTreq, CTreq / rot.sigma, rad2deg(t), b.FM, b.kappa, ...
                  P / 1e6, m.P_ideal / 1e6, W * g / P, rad2deg(max(b.alpha)), rad2deg(max(b.alpha)) <= ALPHA_STALL, ...
                  'VariableNames', {'R_m', 'sigma', 'h_m', 'mass_kg', 'rho', 'CT', 'CT_over_sigma', ...
                  'theta75_deg', 'FM', 'kappa', 'P_MW', 'Pideal_MW', 'PL_NW', 'alphaMax_deg', 'below_stall'})]; %#ok<AGROW>
        end
    end
end
writetable(Dp, fullfile(out, 'C_design_points.csv'));
disp(Dp(Dp.mass_kg == 27500 & ismember(Dp.h_m, [0 4000]), :));
end
