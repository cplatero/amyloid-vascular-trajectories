function resumen = tab_profile_vascular(cohort, dataDir, bLong, bVerbose)
% TAB_PROFILE_VASCULAR
%   Reproduces the manuscript's supplementary Table S10 (cohort = 'ADNI')
%   or S11 (cohort = 'NACC'): sociodemographic and cognitive profile by
%   baseline vascular burden (V- vs V+, WMH threshold = 10 ml), for the
%   CU and MCI groups side by side, with a two-sided Wilcoxon rank-sum
%   test (continuous variables) or chi-squared test (Sex, APOE4)
%   comparing V- vs V+ within each group.
%
%   resumen = TAB_PROFILE_VASCULAR(cohort)
%   resumen = TAB_PROFILE_VASCULAR(cohort, dataDir)
%   resumen = TAB_PROFILE_VASCULAR(cohort, dataDir, bLong)
%   resumen = TAB_PROFILE_VASCULAR(cohort, dataDir, bLong, bVerbose)
%
%   INPUTS
%     cohort   : 'ADNI' (-> Table S10) | 'NACC' (-> Table S11)
%     dataDir  : folder containing the CSV files (default: 'data')
%     bLong    : 1 (default) -> subjects with a well-posed follow-up time
%                (>= 2 visits); matches the published numbers. 0 -> no
%                follow-up restriction. See LOAD_ADNI_CROSS_TABLE /
%                LOAD_NACC_CROSS_TABLE.
%     bVerbose : 1 -> also print a ready-to-paste LaTeX tabular body
%                0 -> silent, only returns "resumen" (default: 1)
%
%   REQUIRED INPUT FILES
%     ADNI_PET_amyloid.csv or ADNI_WMH.csv (cohort = 'ADNI'; either file
%     works, since both carry WMH_bl - see prepare/adni_prepare.m) or
%     NACC_amyloid_WMH.csv (cohort = 'NACC')
%
%   OUTPUT
%     resumen : table with one row per variable (N, Age, Sex (%% female),
%               APOE4 (%% positive), Education, WMH (ml), CDRSB, MEM, EF,
%               LAN) and columns CU_Vminus, CU_Vplus, CU_pvalue,
%               MCI_Vminus, MCI_Vplus, MCI_pvalue.
%
%   Author: Carlos Platero (UPM), with the collaboration of Claude (Anthropic)
% -------------------------------------------------------------------------

if nargin < 2 || isempty(dataDir), dataDir = fullfile('data'); end
if nargin < 3 || isempty(bLong), bLong = 1; end
if nargin < 4 || isempty(bVerbose), bVerbose = 1; end
if ~ismember(upper(cohort), {'ADNI','NACC'})
    error('tab_profile_vascular:cohort', 'cohort must be ''ADNI'' or ''NACC''.');
end
cohort = upper(cohort);
TH_WMH = 10; % ml, matching the rest of the pipeline

groupNames = {'CU', 'MCI'};
blocks = cell(1, 2);

for group = 1:2
    if strcmp(cohort, 'ADNI')
        T = load_ADNI_cross_table(dataDir, group, bLong);
    else
        T = load_NACC_cross_table(dataDir, group, bLong);
    end

    T = T(~isnan(T.WMH), :);
    maskMinus = T.WMH < TH_WMH;
    maskPlus  = T.WMH >= TH_WMH;

    sMinus = group_stats(T, maskMinus);
    sPlus  = group_stats(T, maskPlus);
    p      = compare_pvalues(T, maskMinus, maskPlus);
    p.WMH  = ranksum_between(T.WMH(maskMinus), T.WMH(maskPlus));

    blocks{group} = struct('sMinus', sMinus, 'sPlus', sPlus, 'p', p);
end

varNames = {'N','Age','Sex_pctFemale','APOE4_pct','Educ','WMH','CDRSB','MEM','EF','LAN'};

resumen = build_rows(varNames, blocks);

if bVerbose
    tableLabel = ternary(strcmp(cohort,'ADNI'), 'S10 (ADNI)', 'S11 (NACC)');
    fprintf('Table %s - sociodemographic/cognitive profile by vascular burden\n', tableLabel);
    disp(resumen);
    fprintf('\nLaTeX tabular body:\n');
    print_latex_rows(resumen);
end

end

% =========================================================================
function resumen = build_rows(varNames, blocks)

Variable = varNames';
CU_Vminus  = cell(numel(varNames), 1);
CU_Vplus   = cell(numel(varNames), 1);
CU_pvalue  = cell(numel(varNames), 1);
MCI_Vminus = cell(numel(varNames), 1);
MCI_Vplus  = cell(numel(varNames), 1);
MCI_pvalue = cell(numel(varNames), 1);

for i = 1:numel(varNames)
    [CU_Vminus{i}, CU_Vplus{i}, CU_pvalue{i}]   = format_var(varNames{i}, blocks{1});
    [MCI_Vminus{i}, MCI_Vplus{i}, MCI_pvalue{i}] = format_var(varNames{i}, blocks{2});
end

resumen = table(Variable, CU_Vminus, CU_Vplus, CU_pvalue, MCI_Vminus, MCI_Vplus, MCI_pvalue);
end

function [strMinus, strPlus, strP] = format_var(varName, block)
switch varName
    case 'N'
        strMinus = sprintf('%d', block.sMinus.N);
        strPlus  = sprintf('%d', block.sPlus.N);
        strP     = '--';
    case 'Sex_pctFemale'
        strMinus = sprintf('%.1f', block.sMinus.Sex_pct);
        strPlus  = sprintf('%.1f', block.sPlus.Sex_pct);
        strP     = pfmt(block.p.Sex);
    case 'APOE4_pct'
        strMinus = sprintf('%.1f', block.sMinus.APOE4_pct);
        strPlus  = sprintf('%.1f', block.sPlus.APOE4_pct);
        strP     = pfmt(block.p.APOE4);
    case 'WMH'
        strMinus = sprintf('%.2f (%.2f)', block.sMinus.WMH_m, block.sMinus.WMH_sd);
        strPlus  = sprintf('%.2f (%.2f)', block.sPlus.WMH_m, block.sPlus.WMH_sd);
        strP     = pfmt(block.p.WMH);
    otherwise
        mField  = [varName '_m'];
        sdField = [varName '_sd'];
        strMinus = sprintf('%.2f (%.2f)', block.sMinus.(mField), block.sMinus.(sdField));
        strPlus  = sprintf('%.2f (%.2f)', block.sPlus.(mField), block.sPlus.(sdField));
        strP     = pfmt(block.p.(varName));
end
end

function s = pfmt(p)
if isnan(p)
    s = '--';
elseif p < 0.001
    s = '<0.001';
else
    s = sprintf('%.3f', p);
end
end

function pval = ranksum_between(x, y)
x = x(~isnan(x));
y = y(~isnan(y));
if isempty(x) || isempty(y)
    pval = NaN;
else
    pval = ranksum(x, y);
end
end

function print_latex_rows(resumen)
for i = 1:height(resumen)
    fprintf('%s & %s & %s & %s & %s & %s & %s \\\\\n', ...
        resumen.Variable{i}, resumen.CU_Vminus{i}, resumen.CU_Vplus{i}, resumen.CU_pvalue{i}, ...
        resumen.MCI_Vminus{i}, resumen.MCI_Vplus{i}, resumen.MCI_pvalue{i});
end
end

function out = ternary(cond, a, b)
if cond, out = a; else, out = b; end
end
