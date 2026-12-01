function resumen = tab_profile_amyloid(cohort, dataDir, bLong, bVerbose)
% TAB_PROFILE_AMYLOID
%   Reproduces the manuscript's supplementary Table S8 (cohort = 'ADNI')
%   or S9 (cohort = 'NACC'): sociodemographic and cognitive profile by
%   baseline amyloid status (A- vs A+), for the CU and MCI groups side
%   by side, with a two-sided Wilcoxon rank-sum test (continuous
%   variables) or chi-squared test (Sex, APOE4) comparing A- vs A+
%   within each group.
%
%   resumen = TAB_PROFILE_AMYLOID(cohort)
%   resumen = TAB_PROFILE_AMYLOID(cohort, dataDir)
%   resumen = TAB_PROFILE_AMYLOID(cohort, dataDir, bLong)
%   resumen = TAB_PROFILE_AMYLOID(cohort, dataDir, bLong, bVerbose)
%
%   INPUTS
%     cohort   : 'ADNI' (-> Table S8) | 'NACC' (-> Table S9)
%     dataDir  : folder containing the CSV files (default: './data')
%     bLong    : 1 (default) -> subjects with a well-posed follow-up time
%                (>= 2 visits); matches the published numbers. 0 -> no
%                follow-up restriction. See LOAD_ADNI_CROSS_TABLE /
%                LOAD_NACC_CROSS_TABLE.
%     bVerbose : 1 -> also print a ready-to-paste LaTeX tabular body
%                0 -> silent, only returns "resumen" (default: 1)
%
%   REQUIRED INPUT FILES
%     ADNI_PET_amyloid.csv (cohort = 'ADNI') or NACC_amyloid_WMH.csv
%     (cohort = 'NACC')
%
%   OUTPUT
%     resumen : table with one row per variable (N, Age, Sex (%% female),
%               APOE4 (%% positive), Education, CDRSB, MEM, EF, LAN, and
%               VS for cohort = 'ADNI' only) and columns
%               CU_Aminus, CU_Aplus, CU_pvalue, MCI_Aminus, MCI_Aplus,
%               MCI_pvalue. Cells are pre-formatted "mean (SD)" strings
%               (or counts/percentages for N, Sex, APOE4).
%
%   Author: Carlos Platero (UPM), with the collaboration of Claude (Anthropic)
% -------------------------------------------------------------------------

if nargin < 2 || isempty(dataDir), dataDir = fullfile('data'); end
if nargin < 3 || isempty(bLong), bLong = 1; end
if nargin < 4 || isempty(bVerbose), bVerbose = 1; end
if ~ismember(upper(cohort), {'ADNI','NACC'})
    error('tab_profile_amyloid:cohort', 'cohort must be ''ADNI'' or ''NACC''.');
end
cohort = upper(cohort);

groupNames = {'CU', 'MCI'};
blocks = cell(1, 2);

for group = 1:2
    if strcmp(cohort, 'ADNI')
        T = load_ADNI_cross_table(dataDir, group, bLong);
    else
        T = load_NACC_cross_table(dataDir, group, bLong);
    end

    validA = T.AmyloidStatus == 0 | T.AmyloidStatus == 1;
    T = T(validA, :);
    maskMinus = T.AmyloidStatus == 0;
    maskPlus  = T.AmyloidStatus == 1;

    sMinus = group_stats(T, maskMinus);
    sPlus  = group_stats(T, maskPlus);
    p      = compare_pvalues(T, maskMinus, maskPlus);

    blocks{group} = struct('sMinus', sMinus, 'sPlus', sPlus, 'p', p);
end

varNames = {'N','Age','Sex_pctFemale','APOE4_pct','Educ','CDRSB','MEM','EF','LAN'};
if strcmp(cohort, 'ADNI')
    varNames{end+1} = 'VS';
end

resumen = build_rows(varNames, blocks, groupNames);

if bVerbose
    tableLabel = ternary(strcmp(cohort,'ADNI'), 'S8 (ADNI)', 'S9 (NACC)');
    fprintf('Table %s - sociodemographic/cognitive profile by amyloid status\n', tableLabel);
    disp(resumen);
    fprintf('\nLaTeX tabular body:\n');
    print_latex_rows(resumen);
end

end

% =========================================================================
function resumen = build_rows(varNames, blocks, groupNames)

Variable = varNames';
CU_Aminus  = cell(numel(varNames), 1);
CU_Aplus   = cell(numel(varNames), 1);
CU_pvalue  = cell(numel(varNames), 1);
MCI_Aminus = cell(numel(varNames), 1);
MCI_Aplus  = cell(numel(varNames), 1);
MCI_pvalue = cell(numel(varNames), 1);

for i = 1:numel(varNames)
    [CU_Aminus{i}, CU_Aplus{i}, CU_pvalue{i}]   = format_var(varNames{i}, blocks{1});
    [MCI_Aminus{i}, MCI_Aplus{i}, MCI_pvalue{i}] = format_var(varNames{i}, blocks{2});
end

resumen = table(Variable, CU_Aminus, CU_Aplus, CU_pvalue, MCI_Aminus, MCI_Aplus, MCI_pvalue);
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

function print_latex_rows(resumen)
for i = 1:height(resumen)
    fprintf('%s & %s & %s & %s & %s & %s & %s \\\\\n', ...
        resumen.Variable{i}, resumen.CU_Aminus{i}, resumen.CU_Aplus{i}, resumen.CU_pvalue{i}, ...
        resumen.MCI_Aminus{i}, resumen.MCI_Aplus{i}, resumen.MCI_pvalue{i});
end
end

function out = ternary(cond, a, b)
if cond, out = a; else, out = b; end
end
