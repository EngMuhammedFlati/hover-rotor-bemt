function validate_knight_hefner()
%VALIDATE_KNIGHT_HEFNER  Compare the hover code with the Knight & Hefner (1937) rotor tests.
%   Source: M. Knight and R. A. Hefner, Static Thrust Analysis of the Lifting Airscrew,
%           NACA TN-626, 1937 (NTRS 19930081433). Tables I-IV (rotors), V-VI (airfoil).
%   Rotors: R = 2.5 ft, c = 2 in, NACA 0015, untwisted, constant chord from r = 5 in to the tip,
%           Nb = 2, 3, 4, 5, about 960 rpm, tip Re = 242,000 (tip Mach about 0.22).
%   IMPORTANT: Knight & Hefner define T = (rho/2) pi R^2 (Omega R)^2 C_T and
%              Q = (rho/2) pi R^2 (Omega R)^2 R C_Q, so C_T(modern) = C_T/2, C_P(modern) = C_Q/2.
%   Airfoil inputs come from their separate 2D airfoil tests, NOT from the rotor data:
%       a0 = 5.75 /rad,  Cd = 0.0113 + 0.75 alpha^2   (TN-626 p. 19-24, fig. 9, tables V-VI)
%   Run from hover_project:  matlab -batch "addpath('src','validation'); validate_knight_hefner"
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(fullfile(root, 'src'));
outdir = fullfile(root, 'results', 'validation');
if ~exist(outdir, 'dir'), mkdir(outdir); end

D = readtable(fullfile(here, 'knight_hefner_1937_data.csv'));

%% 1. Check the transcription against the report's own derived columns
Ts = D.CT_KH ./ D.sigma.^2;  Qs = D.CQ_KH ./ D.sigma.^3;
eT = abs(Ts - D.Tsigma_table) ./ max(D.Tsigma_table, 0.05);
eQ = abs(Qs - D.Qsigma_table) ./ D.Qsigma_table;
fprintf('Transcription check: max rel. difference T_sigma %.3f, Q_sigma %.3f (table rounding is about 0.01)\n', ...
        max(eT), max(eQ));
if max(eT) > 0.02 || max(eQ) > 0.02
    bad = find(eT > 0.02 | eQ > 0.02);
    disp(D(bad, :));
    error('validate:transcription', 'A typed table value does not match the report.');
end

%% 2. Airfoil fit from tables V and VI (check of the stated a0 and Cd values)
A = readtable(fullfile(here, 'knight_hefner_0015_airfoil.csv'));
al = deg2rad(A.alpha_deg);
lin = abs(A.alpha_deg) <= 7;
pL  = polyfit(al(lin), A.CL(lin), 1);
drg = abs(A.alpha_deg) <= 9;
cfit = [ones(sum(drg), 1), al(drg).^2] \ A.CD0(drg);
fprintf('Own fit of tables V-VI: a0 = %.2f /rad (report 5.75), Cd = %.4f + %.2f alpha^2 (report 0.0113 + 0.75 alpha^2)\n', ...
        pL(1), cfit(1), cfit(2));

%% 3. Models
base = struct('a0', 5.75, 'twist', 0, 'Cd', [0.0113 0 0.75], 'r0', 5 / 30, 'N', 400);
models = {'BEMT_tiploss', true; 'BEMT_noTiploss', false};
dth = deg2rad(0.05);                       % blade angle accuracy of the tests

P = D(:, {'rotor', 'Nb', 'sigma', 'theta_deg'});
P.CT_exp = D.CT_KH / 2;  P.CP_exp = D.CQ_KH / 2;
P.FM_exp = P.CT_exp.^1.5 ./ (sqrt(2) * P.CP_exp);
for m = 1:size(models, 1)
    nm = models{m, 1};
    CT = nan(height(P), 1); CP = CT; uCT = CT; CPsame = CT; FMsame = CT; amax = CT;
    for i = 1:height(P)
        rot = base; rot.Nb = P.Nb(i); rot.sigma = P.sigma(i); rot.tipLoss = models{m, 2};
        th = deg2rad(P.theta_deg(i));
        b = bemt_hover(rot, th);
        CT(i) = b.CT; CP(i) = b.CP; amax(i) = rad2deg(max(b.alpha));
        bp = bemt_hover(rot, th + dth); bm = bemt_hover(rot, max(th - dth, 0));
        uCT(i) = sqrt((0.01 * P.CT_exp(i))^2 + (0.5 * (bp.CT - bm.CT))^2);
        if P.CT_exp(i) > 0                 % power at the measured thrust
            ths = fzero(@(t) bemt_hover(rot, t).CT - P.CT_exp(i), th);
            bs = bemt_hover(rot, ths);
            CPsame(i) = bs.CP; FMsame(i) = bs.FM;
        end
    end
    P.(['CT_' nm]) = CT; P.(['CP_' nm]) = CP;
    P.(['CPatCT_' nm]) = CPsame; P.(['FMatCT_' nm]) = FMsame;
    P.(['alphaMax_deg_' nm]) = amax;
    if m == 1, P.uCT_exp = uCT; end
end
% Modified momentum theory at the measured thrust: kappa = 1.15, Cd0 = 0.0113
P.CPatCT_MMT = 1.15 * P.CT_exp.^1.5 / sqrt(2) + P.sigma * 0.0113 / 8;
P.uCP_exp = 0.01 * P.CP_exp;
writetable(P, fullfile(outdir, 'knight_hefner_points.csv'));

%% 4. Smooth curves for the plots
C = table();
for k = unique(D.rotor)'
    s = D(D.rotor == k, :);
    th = deg2rad(linspace(0, 12, 61))';
    for m = 1:size(models, 1)
        rot = base; rot.Nb = s.Nb(1); rot.sigma = s.sigma(1); rot.tipLoss = models{m, 2};
        CT = zeros(size(th)); CP = CT;
        for j = 1:numel(th)
            b = bemt_hover(rot, th(j)); CT(j) = b.CT; CP(j) = b.CP;
        end
        C = [C; table(repmat(k, numel(th), 1), repmat(s.Nb(1), numel(th), 1), repmat(s.sigma(1), numel(th), 1), ...
             repmat(string(models{m, 1}), numel(th), 1), rad2deg(th), CT, CP, ...
             'VariableNames', {'rotor', 'Nb', 'sigma', 'model', 'theta_deg', 'CT', 'CP'})]; %#ok<AGROW>
    end
end
writetable(C, fullfile(outdir, 'knight_hefner_curves.csv'));

%% 5. Error summary (points with theta >= 2 deg; theta = 0, 1 deg have very small C_T)
use = P.theta_deg >= 2;
S = table();
for k = [unique(D.rotor)' 0]
    if k == 0, sel = use; lab = "all"; else, sel = use & P.rotor == k; lab = string(sprintf('Nb=%d', P.Nb(find(P.rotor == k, 1)))); end
    row = table(lab, sum(sel), ...
        mean(abs(P.CT_BEMT_tiploss(sel) ./ P.CT_exp(sel) - 1)) * 100, ...
        mean(abs(P.CT_BEMT_noTiploss(sel) ./ P.CT_exp(sel) - 1)) * 100, ...
        mean(abs(P.CPatCT_BEMT_tiploss(sel) ./ P.CP_exp(sel) - 1)) * 100, ...
        mean(abs(P.CPatCT_BEMT_noTiploss(sel) ./ P.CP_exp(sel) - 1)) * 100, ...
        mean(abs(P.CPatCT_MMT(sel) ./ P.CP_exp(sel) - 1)) * 100, ...
        'VariableNames', {'rotor', 'n', 'CT_err_BEMT_tip_pct', 'CT_err_BEMT_noTip_pct', ...
                          'CPatCT_err_BEMT_tip_pct', 'CPatCT_err_BEMT_noTip_pct', 'CPatCT_err_MMT_pct'});
    S = [S; row]; %#ok<AGROW>
end
writetable(S, fullfile(outdir, 'knight_hefner_summary.csv'));
disp(S);
fprintf('Points with theta >= 2 deg where BEMT (tip loss) C_T is within the test uncertainty: %d of %d\n', ...
    sum(abs(P.CT_BEMT_tiploss(use) - P.CT_exp(use)) <= 2 * P.uCT_exp(use)), sum(use));

%% 6. Sensitivity to the root cutout (fairing from r = 1.5 in to 5 in)
rot = base; rot.Nb = 4; rot.sigma = 0.0849; rot.tipLoss = true;
for r0 = [1.5 / 30, 5 / 30]
    rot.r0 = r0; b = bemt_hover(rot, deg2rad(8));
    fprintf('root cutout r0 = %.3f: C_T(8 deg, Nb = 4) = %.5f, C_P = %.6f\n', r0, b.CT, b.CP);
end
end
