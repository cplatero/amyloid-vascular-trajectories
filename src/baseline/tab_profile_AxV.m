function resumen = tab_profile_AxV(dataDir, bLong, bVerbose)
% TAB_PROFILE_AXV
%   Reproduces the manuscript's supplementary Table S12, "Vascular burden
%   within each amyloid stratum": within each amyloid stratum (A- and A+ separately)
%   compares V- vs V+ subjects on Age, APOE4 (%% positive), CDRSB, MEM,
%   EF and LAN, for every (cohort, group) combination
%   (ADNI CU, ADNI MCI, NACC CU, NACC MCI).
%
%   resumen = TAB_PROFILE_AXV(dataDir)
%   resumen = TAB_PROFILE_AXV(dataDir, bLong)
%   resumen = TAB_PROFILE_AXV(dataDir, bLong, bVerbose)
%
%   INPUTS
%     dataDir  : folder containing the CSV files (default: 'data')
%     bLong    : 1 (default) -> subjects with a well-posed follow-up time
%                (>= 2 visits); matches the published numbers. 0 -> no
%                follow-up restriction. See LOAD_ADNI_CROSS_TABLE /
%                LOAD_NACC_CROSS_TABLE.
%     bVerbose : 1 -> also print a ready-to-paste LaTeX tabular body
%                0 -> silent, only returns "resumen" (default: 1)
%
%   REQUIRED INPUT FILES 
%     ADNI_PET_amyloid.csv, NACC_amyloid_WMH.csv
%
%   OUTPUT
%     resumen : table with one row per (Cohort, Group, AmyloidStratum)
%               [8 rows: {ADNI,NACC} x {CU,MCI} x {A-,A+}], columns
%               N_Vminus, N_Vplus, and, for each of Age/APOE4/CDRSB/MEM/
%               EF/LAN: <Var>_Vminus, <Var>_Vplus, <Var>_p
%
%   Author: Carlos Platero (UPM), with the collaboration of Claude (Anthropic)
% -------------------------------------------------------------------------

if nargin < 1 || isempty(dataDir), dataDir = fullfile('data'); end
if nargin < 2 || isempty(bLong), bLong = 1; end
if nargin < 3 || isempty(bVerbose), bVerbose = 1; end
TH_WMH = 10; % ml, matching the rest of the pipeline

cohorts = {'ADNI','NACC'};
groupNames = {'CU','MCI'};
strataNames = {'A-','A+'};
varNames = {'Age','APOE4','CDRSB','MEM','EF','LAN'};

rows = table();
for c = 1:numel(cohorts)
    cohort = cohorts{c};
    for group = 1:2
        if strcmp(cohort, 'ADNI')
            T = load_ADNI_cross_table(dataDir, group, bLong);
        else
            T = load_NACC_cross_table(dataDir, group, bLong);
        end

        validA = T.AmyloidStatus == 0 | T.AmyloidStatus == 1;
        T = T(validA & ~isnan(T.WMH), :);

        for stratum = 1:2 % 1 = A-, 2 = A+
            if stratum == 1
                maskA = T.AmyloidStatus == 0;
            else
                maskA = T.AmyloidStatus == 1;
            end
            Ts = T(maskA, :);
            maskVminus = Ts.WMH < TH_WMH;
            maskVplus  = Ts.WMH >= TH_WMH;

            sMinus = group_stats(Ts, maskVminus);
            sPlus  = group_stats(Ts, maskVplus);
            p      = compare_pvalues(Ts, maskVminus, maskVplus);

            row = build_row(cohort, groupNames{group}, strataNames{stratum}, ...
                sMinus, sPlus, p, varNames);
            rows = [rows; row]; %#ok<AGROW>
        end
    end
end

resumen = rows;

if bVerbose
    fprintf('Table S12 - A x V interaction (V- vs V+ within each amyloid stratum)\n');
    disp(resumen);
    fprintf('\nLaTeX tabular body:\n');
    print_latex_rows(resumen, varNames);
end

end

% =========================================================================
function row = build_row(cohort, groupName, stratumName, sMinus, sPlus, p, varNames)

Cohort = {cohort};
Group = {groupName};
AmyloidStratum = {stratumName};
N_Vminus = sMinus.N;
N_Vplus = sPlus.N;

row = table(Cohort, Group, AmyloidStratum, N_Vminus, N_Vplus);

for i = 1:numel(varNames)
    v = varNames{i};
    switch v
        case 'APOE4'
            vMinus = sMinus.APOE4_pct;
            vPlus  = sPlus.APOE4_pct;
        otherwise
            vMinus = sMinus.([v '_m']);
            vPlus  = sPlus.([v '_m']);
    end
    row.([v '_Vminus']) = vMinus;
    row.([v '_Vplus'])  = vPlus;
    row.([v '_p'])      = p.(v);
end

end

function print_latex_rows(resumen, varNames)
for i = 1:height(resumen)
    fprintf('%s %s (%s) n=%d/%d: ', resumen.Cohort{i}, resumen.Group{i}, ...
        resumen.AmyloidStratum{i}, resumen.N_Vminus(i), resumen.N_Vplus(i));
    for j = 1:numel(varNames)
        v = varNames{j};
        fprintf('%s %.2f/%.2f (p=%s) ', v, resumen.([v '_Vminus'])(i), resumen.([v '_Vplus'])(i), ...
            pfmt(resumen.([v '_p'])(i)));
    end
    fprintf('\n');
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
