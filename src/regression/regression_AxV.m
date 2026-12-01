function R = regression_AxV(dataDir, outDir, bCheckN)
%REGRESSION_AXV  Formal test of the A x V interaction (Tables S13-S16).
%
%   R = regression_AxV(dataDir, outDir)
%
%   One linear model per cohort (ADNI, NACC), baseline group (CU, MCI)
%   and cognitive domain (EF, MEM), Eq. (1) of the paper:
%       y ~ 1 + Age + Education + CL + WMH + CL x WMH
%   y      cognitive composite, unstandardized (ADNI_EF, ADNI_MEM;
%          PHC_EXF, PHC_MEM)
%   CL     amyloid burden in Centiloids at the synthetic baseline
%   WMH    natural logarithm of the WMH volume (ml) at the synthetic baseline
%   Age, Education, CL and WMH are standardized (z-scores) in the sample
%   of each model, and the interaction is the product of the standardized
%   CL and WMH. Each participant contributes one observation: the
%   composite and the age of the first visit with the composite.
%
%   Samples (Section 3.4 of the paper and Section S5.4)
%     ADNI  sample of Table S12: baseline groups with at least two visits,
%           amyloid status and WMH at the synthetic baseline; CL from the
%           first PET with Centiloids (CENTILOIDS_bl).
%     NACC  every participant with Centiloids and WMH at the synthetic
%           baseline, without the filters of UDS version, age or number of
%           visits (the binary amyloid status of NACC comes from the UDS,
%           and only a minority of those participants have Centiloids).
%           Group: diagnosis at the first visit (NACCUDSD_bl 1 or 3).
%
%   The eight interaction terms are corrected with the Holm method. The
%   minimum detectable effect of each interaction (two-sided alpha 0.05,
%   power 0.80) is (1.96 + 0.84) x SE, in units of the composite per SD of
%   CL and per SD of log(WMH).
%
%   Outputs (outDir)
%     regression_AxV.csv        every coefficient of the eight models
%     regression_AxV_terms.csv  interaction terms, Holm-adjusted p and MDE
%     tableS13_reg_ADNI_CU.tex, tableS14_reg_NACC_CU.tex,
%     tableS15_reg_ADNI_MCI.tex, tableS16_reg_NACC_MCI.tex
%
%   Reconstructed from the description in the paper: the original script
%   is not available. Compare n and coefficients with Tables S13-S16.
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

if nargin < 1 || isempty(dataDir), dataDir = fullfile('data'); end
if nargin < 2 || isempty(outDir),  outDir = pwd; end
if nargin < 3 || isempty(bCheckN), bCheckN = true; end
if ~exist(outDir, 'dir'), mkdir(outDir); end

COH = {'ADNI', 'NACC'};  GRP = {'CU', 'MCI'};  DOM = {'EF', 'MEM'};
NREF = struct('ADNI', [564 569], 'NACC', [384 100]);       % n of Tables S13-S16
TERMS = {'(Intercept)', 'Age', 'Educ', 'CL', 'WMH', 'CL:WMH'};
LAB   = {'Intercept', 'Age', 'Education', 'CL', 'WMH', '\textbf{CL$\times$WMH}'};
TNUM  = struct('ADNI_CU', 'S13', 'NACC_CU', 'S14', 'ADNI_MCI', 'S15', 'NACC_MCI', 'S16');

rows = {};  terms = {};  M = struct();
for c = 1:2
    for g = 1:2
        for d = 1:2
            X = model_sample(dataDir, COH{c}, g, DOM{d});
            Z = table(X.y, zs(X.Age), zs(X.Educ), zs(X.CL), zs(log(X.WMH)), ...
                'VariableNames', {'y', 'Age', 'Educ', 'CL', 'WMH'});
            mdl = fitlm(Z, 'y ~ 1 + Age + Educ + CL + WMH + CL:WMH');
            cf = mdl.Coefficients;
            key = sprintf('%s_%s_%s', COH{c}, GRP{g}, DOM{d});
            M.(key) = struct('n', mdl.NumObservations, 'coef', cf);
            for t = 1:numel(TERMS)
                k = find(strcmp(cf.Properties.RowNames, TERMS{t}), 1);
                rows(end+1, :) = {COH{c}, GRP{g}, DOM{d}, mdl.NumObservations, TERMS{t}, ...
                    cf.Estimate(k), cf.SE(k), cf.pValue(k)}; %#ok<AGROW>
            end
            k = find(strcmp(cf.Properties.RowNames, 'CL:WMH'), 1);
            terms(end+1, :) = {COH{c}, GRP{g}, DOM{d}, mdl.NumObservations, ...
                cf.Estimate(k), cf.SE(k), cf.pValue(k), 2.80 * cf.SE(k)}; %#ok<AGROW>
            fprintf('[reg] %s %s %-3s n = %4d   CLxWMH = %+.4f (SE %.4f, p = %.3f)\n', COH{c}, GRP{g}, ...
                DOM{d}, mdl.NumObservations, cf.Estimate(k), cf.SE(k), cf.pValue(k));
            if bCheckN && mdl.NumObservations ~= NREF.(COH{c})(g)
                fprintf(2, '      n differs from the paper (%d)\n', NREF.(COH{c})(g));
            end
        end
    end
end

R = cell2table(rows, 'VariableNames', {'cohort', 'group', 'domain', 'n', 'term', 'beta', 'SE', 'p'});
writetable(R, fullfile(outDir, 'regression_AxV.csv'));
Tm = cell2table(terms, 'VariableNames', {'cohort', 'group', 'domain', 'n', 'beta', 'SE', 'p', 'MDE'});
Tm.p_Holm = holm(Tm.p);
Tm.reject_Holm = Tm.p_Holm < 0.05;
writetable(Tm, fullfile(outDir, 'regression_AxV_terms.csv'));
fprintf('[reg] Holm (m = %d): smallest p = %.3f, threshold %.4f; rejected: %d\n', ...
    height(Tm), min(Tm.p), 0.05 / height(Tm), sum(Tm.reject_Holm));

% Tables S13-S16
for g = 1:2
    for c = 1:2
        key = sprintf('%s_%s', COH{c}, GRP{g});
        f = fullfile(outDir, sprintf('table%s_reg_%s_%s.tex', TNUM.(key), COH{c}, GRP{g}));
        fid = fopen(f, 'w');
        fprintf(fid, '%% Auto-generated by regression_AxV.m\n\\begin{table}[!htbp]\n  \\centering\n');
        fprintf(fid, ['  \\caption{Linear regression models, %s (%s). One observation per participant (synthetic baseline). ' ...
            '$n$, participants. Standardized predictors. The interaction term is in bold. SE, standard error; ' ...
            'CL, Centiloids; WMH, natural logarithm of WMH volume; EF, executive function; MEM, memory.}\n'], GRP{g}, COH{c});
        fprintf(fid, '  \\label{tab:S_reg_%s_%s}\n  \\begin{tabular}{lcccccc}\n    \\toprule\n', lower(COH{c}), lower(GRP{g}));
        fprintf(fid, '    & \\multicolumn{3}{c}{\\textbf{EF [n=%d]}}\n    & \\multicolumn{3}{c}{\\textbf{MEM [n=%d]}} \\\\\n', ...
            M.([key '_EF']).n, M.([key '_MEM']).n);
        fprintf(fid, '    \\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\n');
        fprintf(fid, '    \\textbf{Factor} & $\\hat{\\beta}$ & SE & $p$ & $\\hat{\\beta}$ & SE & $p$ \\\\\n    \\midrule\n');
        for t = 1:numel(TERMS)
            cells = {};
            for d = 1:2
                cf = M.(sprintf('%s_%s', key, DOM{d})).coef;
                k = find(strcmp(cf.Properties.RowNames, TERMS{t}), 1);
                v = {num(cf.Estimate(k)), sprintf('%.4f', cf.SE(k)), pfmt(cf.pValue(k))};
                if t == numel(TERMS), v = cellfun(@(s) ['\textbf{' s '}'], v, 'UniformOutput', false); end
                cells = [cells, v]; %#ok<AGROW>
            end
            fprintf(fid, '    %s & %s \\\\\n', LAB{t}, strjoin(cells, ' & '));
        end
        fprintf(fid, '    \\bottomrule\n  \\end{tabular}\n\\end{table}\n');
        fclose(fid);
        fprintf('[reg] %s\n', f);
    end
end
end


%% ========================================================================
function X = model_sample(dataDir, cohort, g, dom)
% One row per participant: y, Age, Educ, CL, WMH (complete cases).
if strcmp(cohort, 'ADNI')
    A = readtable(fullfile(dataDir, 'ADNI_PET_amyloid_long.csv'), 'TextType', 'string');
    A = A(A.ExportGroup == g, :);
    B = A(A.M == 0 & (A.AMYLOID_STATUS_bl == 0 | A.AMYLOID_STATUS_bl == 1) & ~isnan(A.WMH_bl), :);
    [~, iu] = unique(B.RID, 'stable');  B = B(iu, :);
    yv = A.(['ADNI_' dom]);
    [yb, Mb] = first_visit(A.RID, A.M, yv, A.M);
    [tf, loc] = ismember(B.RID, unique_ids(A.RID));
    X = table();
    X.y    = nan(height(B), 1);  X.Age = X.y;
    X.y(tf)   = yb(loc(tf));
    X.Age(tf) = B.AGE(tf) + Mb(loc(tf)) / 12;
    X.Educ = B.PTEDUCAT;
    X.CL   = B.CENTILOIDS_bl;
    X.WMH  = B.WMH_bl;
else
    N = readtable(fullfile(dataDir, 'NACC_amyloid_WMH.csv'), 'TextType', 'string');
    code = [1 3];
    N = N(N.NACCUDSD_bl == code(g) & ~isnan(N.CENTILOIDS_bl) & ~isnan(N.WMH_bl), :);
    col = struct('EF', 'PHC_EXF', 'MEM', 'PHC_MEM');
    [yb, ageb] = first_visit(N.NACCID, N.NACCVNUM, N.(col.(dom)), N.NACCAGE);
    ids = unique_ids(N.NACCID);
    B = N(N.NACCVNUM == min_by(N.NACCID, N.NACCVNUM), :);
    [~, iu] = unique(B.NACCID, 'stable');  B = B(iu, :);
    [~, loc] = ismember(B.NACCID, ids);
    educ = B.EDUC;  educ(educ > 36) = NaN;
    X = table(yb(loc), ageb(loc), educ, B.CENTILOIDS_bl, B.WMH_bl, ...
        'VariableNames', {'y', 'Age', 'Educ', 'CL', 'WMH'});
end
ok = all(~isnan(X{:, :}), 2) & X.WMH > 0;
X = X(ok, :);
end


function [yb, ob] = first_visit(id, order, y, other)
% Per participant (sorted unique ids): first non-NaN y by order, and the
% value of "other" at that visit.
ids = unique_ids(id);
[~, g] = ismember(id, ids);
yb = nan(numel(ids), 1);  ob = yb;
[~, ord] = sortrows([g, double(order)]);
for k = ord(:)'
    if isnan(yb(g(k))) && ~isnan(y(k))
        yb(g(k)) = y(k);  ob(g(k)) = other(k);
    end
end
end

function u = unique_ids(id)
u = unique(id);
end

function m = min_by(id, x)
[g, ~] = findgroups(id);
mn = splitapply(@min, x, g);
m = mn(g);
end

function z = zs(x)
z = (x - mean(x, 'omitnan')) ./ std(x, 'omitnan');
end

function p = holm(p)
m = numel(p);
[ps, ord] = sort(p);
adj = min(1, cummax((m - (1:m)' + 1) .* ps));
p = nan(m, 1);  p(ord) = adj;
end

function s = num(x)
s = strrep(sprintf('%.4f', x), '-', '$-$');
end

function s = pfmt(p)
if p < 0.001, s = '$<$0.001'; else, s = sprintf('%.3f', p); end
end
