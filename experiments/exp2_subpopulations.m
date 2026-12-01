function exp2_subpopulations(mode)
%EXP2_SUBPOPULATIONS  Subpopulations by biomarker availability (Table 2).
%
%   exp2_subpopulations('real')
%
%   For each cohort and baseline group, four nested subpopulations of the
%   participants with at least two visits: TOTAL, PET (amyloid status at
%   the synthetic baseline), WMH and PET+WMH. For each one: N, conversion
%   within 4 years (raw proportion), A+ % and V+ %.
%
%   Paper item: Table 2 (table2_subpopulations.csv; LaTeX body in log.txt)
%   Outputs: results/<mode>/exp2_subpopulations/
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

if nargin < 1, mode = 'real'; end
C = config(mode);
out = fullfile(C.resultsDir, 'exp2_subpopulations');
if ~exist(out, 'dir'), mkdir(out); end
diary(fullfile(out, 'log.txt'));  cleanup = onCleanup(@() diary('off'));

R = tab_subpopulations(C.dataDir, 1, 1);
writetable(R, fullfile(out, 'table2_subpopulations.csv'));
if C.CHECK_N
    fprintf('\n[exp2] N (prepared / paper)\n');
    disp([R.N_ADNI, [734 607 580 564 921 647 583 569]', R.N_NACC, [5751 1217 836 311 3059 1152 442 198]']);
end
end
