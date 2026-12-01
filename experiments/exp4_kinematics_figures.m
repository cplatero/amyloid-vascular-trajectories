function exp4_kinematics_figures(mode)
%EXP4_KINEMATICS_FIGURES  A x V trajectories on the disease-time axis.
%
%   exp4_kinematics_figures('real')
%
%   One figure per cohort and transition: rows A+ and A-, V- (green) and
%   V+ (red) curves of MEM, EF, Centiloids and WMH (local-linear
%   sw-LOESS, bw = 3 years, coverage range P10-P90), and the metrics of
%   every curve. The p-values are those of exp3 (same permutations as
%   Table 3), and p_cal comes from its calibrated simulation. WMH, the
%   marker that defines the stratification, is tested here.
%
%   Paper items (check against the final PDF)
%     Fig. 1      fig/HN_ADNI_CU2MCI_AxV.png (A), fig/HN_ADNI_MCI2Dem_AxV.png (B)
%     Fig. 2      fig/HN_NACC_CU2MCI_AxV.png (A), fig/HN_NACC_MCI2Dem_AxV.png (B)
%     Tables S3-S4  metrics_AxV_ADNI.tex, metrics_AxV_NACC.tex
%   Needs exp3. Outputs: results/<mode>/exp4_kinematics_figures/
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

if nargin < 1, mode = 'real'; end
C = config(mode);
in  = fullfile(C.resultsDir, 'exp3_kinematics_tests');
out = fullfile(C.resultsDir, 'exp4_kinematics_figures');
if ~exist(out, 'dir'), mkdir(out); end
diary(fullfile(out, 'log.txt'));  cleanup = onCleanup(@() diary('off'));
for c = 1:numel(C.cohorts)
    co = C.cohorts{c};
    pFile    = fullfile(in, sprintf('bw_sensitivity_%s_ll.csv', co));
    pcalFile = fullfile(in, sprintf('sim_out_%s', co), 'sim_results.csv');
    if ~exist(pFile, 'file')
        warning('exp4:p', 'No exp3 output for %s: p computed here (run exp3 first to match Table 3).', co);
        pFile = '';
    end
    if ~exist(pcalFile, 'file'), pcalFile = ''; end
    plot_kinematics_AxV(co, C.SHOW_CI, 'pFile', pFile, 'pcalFile', pcalFile, ...
        'saveDir', fullfile(out, 'fig'), 'outDir', out, ...
        'dataDir', C.dataDir, 'tauDir', C.tauDir, 'wmhThreshold', C.WMH_THRESHOLD);
end
end
