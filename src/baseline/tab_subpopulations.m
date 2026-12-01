function resumen = tab_subpopulations(dataDir, bLong, bVerbose)
% TAB_SUBPOPULATIONS
%   Reproduces Table 2 of the paper, "Consistency of the subpopulations
%   according to biomarker availability": for each
%   clinical group (CU, MCI) and cohort (ADNI, NACC), reports N, the
%   raw (non-Kaplan-Meier) conversion rate within a TRUE 4-year window,
%   and the amyloid- and vascular-positivity rates, for four nested
%   subpopulations:
%     TOTAL   - all baseline subjects in the group
%     PET     - subjects with a valid baseline amyloid-PET status
%     WMH     - subjects with a valid baseline WMH value
%     PET+WMH - subjects with both
%
%   resumen = TAB_SUBPOPULATIONS(dataDir)
%   resumen = TAB_SUBPOPULATIONS(dataDir, bLong)
%   resumen = TAB_SUBPOPULATIONS(dataDir, bLong, bVerbose)
%
%   INPUTS
%     dataDir  : folder containing the CSV files (default: './data')
%     bLong    : 1 (default) -> subjects with a well-posed follow-up time
%                (>= 2 visits); matches the published numbers. 0 -> no
%                follow-up restriction. See LOAD_ADNI_CROSS_TABLE /
%                LOAD_NACC_CROSS_TABLE.
%     bVerbose : 1 -> also print a ready-to-paste LaTeX tabular body
%                0 -> silent, only returns "resumen" (default: 1)
%
%   REQUIRED INPUT FILES (under dataDir; built by prepare/run_prepare.m)
%     ADNI_PET_amyloid_long.csv (bLong=1) or ADNI_PET_amyloid.csv (bLong=0),
%     NACC_amyloid_WMH.csv
%
%   OUTPUT
%     resumen : table with one row per (Group, Analysis) and columns
%               N_ADNI, Conv4y_ADNI, Aplus_ADNI, Vplus_ADNI,
%               N_NACC, Conv4y_NACC, Aplus_NACC, Vplus_NACC
%               (Aplus/Vplus are NaN where the manuscript table leaves
%               the cell blank, e.g. Aplus for the WMH-only row)
%
%
%   Author: Carlos Platero (UPM), with the collaboration of Claude (Anthropic)
% -------------------------------------------------------------------------

if nargin < 1 || isempty(dataDir), dataDir = fullfile('data'); end
if nargin < 2 || isempty(bLong), bLong = 1; end
if nargin < 3 || isempty(bVerbose), bVerbose = 1; end

groupNames = {'CU', 'MCI'};
analyses = {'TOTAL', 'PET', 'WMH', 'PET+WMH'};

rows = table();
for group = 1:2
    T_ADNI = load_ADNI_cross_table(dataDir, group, bLong);
    T_NACC = load_NACC_cross_table(dataDir, group, bLong);

    for a = 1:numel(analyses)
        analysis = analyses{a};

        [N_A, Conv_A, Aplus_A, Vplus_A] = analysis_subset_stats(T_ADNI, analysis);
        [N_N, Conv_N, Aplus_N, Vplus_N] = analysis_subset_stats(T_NACC, analysis);

        row = table({groupNames{group}}, {analysis}, N_A, Conv_A, Aplus_A, Vplus_A, ...
            N_N, Conv_N, Aplus_N, Vplus_N, ...
            'VariableNames', {'Group','Analysis','N_ADNI','Conv4y_ADNI','Aplus_ADNI','Vplus_ADNI', ...
                               'N_NACC','Conv4y_NACC','Aplus_NACC','Vplus_NACC'});
        rows = [rows; row]; %#ok<AGROW>
    end
end

resumen = rows;

if bVerbose
    fprintf('Table 2 - biomarker-availability subpopulation consistency\n');
    disp(resumen);
    fprintf('\nLaTeX tabular body:\n');
    for group = 1:2
        gname = groupNames{group};
        gRows = resumen(strcmp(resumen.Group, gname), :);
        for a = 1:height(gRows)
            r = gRows(a, :);
            if a == 1
                labelCell = sprintf('\\textbf{%s} & %s', gname, r.Analysis{1});
            else
                labelCell = sprintf('            & %s', r.Analysis{1});
            end
            fprintf('%s & %s & %s & %s & %s & %s & %s & %s & %s \\\\\n', ...
                labelCell, ...
                num_or_dash(r.N_ADNI), pct_or_dash(r.Conv4y_ADNI), pct_or_dash(r.Aplus_ADNI), pct_or_dash(r.Vplus_ADNI), ...
                num_or_dash(r.N_NACC), pct_or_dash(r.Conv4y_NACC), pct_or_dash(r.Aplus_NACC), pct_or_dash(r.Vplus_NACC));
        end
        if group == 1
            fprintf('\\midrule\n');
        end
    end
end

end

% =========================================================================
function [N, Conv4y, Aplus, Vplus] = analysis_subset_stats(T, analysis)
% Selects the requested subpopulation and computes N, the Kaplan-Meier
% 4-year conversion probability, and the amyloid-/vascular-positivity
% rates. Aplus is only computed for analyses that require a valid
% amyloid status (PET, PET+WMH); Vplus only for analyses that require a
% valid WMH (WMH, PET+WMH); otherwise NaN, matching the blank cells in
% the manuscript table.

validA = T.AmyloidStatus == 0 | T.AmyloidStatus == 1;
validV = ~isnan(T.WMH);

switch analysis
    case 'TOTAL'
        mask = true(height(T), 1);
        reportA = false; reportV = false;
    case 'PET'
        mask = validA;
        reportA = true; reportV = false;
    case 'WMH'
        mask = validV;
        reportA = false; reportV = true;
    case 'PET+WMH'
        mask = validA & validV;
        reportA = true; reportV = true;
    otherwise
        error('analysis_subset_stats:analysis', 'Unknown analysis "%s".', analysis);
end

Tm = T(mask, :);
N = height(Tm);

% Raw (non-Kaplan-Meier) conversion rate within a 4-year window:
% count(Convert==1 & ConvertTimeYears<=4) / N (Table 2, column Conv 4y).
% The Kaplan-Meier estimate of the survival analysis (Table S17) is
% computed in experiments/exp7_survival.m.
n_conv = sum(Tm.Convert == 1 & Tm.ConvertTimeYears <= 4);
Conv4y = 100 * n_conv / N;

if reportA
    Aplus = 100 * mean(Tm.AmyloidStatus == 1);
else
    Aplus = NaN;
end
if reportV
    Vplus = 100 * mean(Tm.WMH >= 10); % TH_WMH = 10 ml, matching the rest of the pipeline
else
    Vplus = NaN;
end

end

% =========================================================================
function conv = km_conversion_rate(Time, Event, max_t)
% Kaplan-Meier cumulative conversion probability at t = max_t years,
% 1 - S(max_t). Not used by Table 2 (kept for comparison with the
% Kaplan-Meier rates of Table S17).

[f, x] = ecdf(Time, 'Censoring', Event == 0, 'Function', 'survivor');
idx = find(x <= max_t, 1, 'last');
s_t = f(idx);
conv = 1 - s_t;

end

function s = num_or_dash(x)
if isnan(x), s = '--'; else, s = sprintf('%d', round(x)); end
end

function s = pct_or_dash(x)
if isnan(x), s = '--'; else, s = sprintf('%.1f', x); end
end
