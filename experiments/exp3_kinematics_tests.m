function exp3_kinematics_tests(mode)
%EXP3_KINEMATICS_TESTS  Permutation tests, calibrated p-values and bandwidth.
%
%   exp3_kinematics_tests('real')
%
%   Comparisons on the disease-time axis, in both cohorts and transitions:
%     A      A+ vs A-                 (MEM, EF, WMH)
%     V      V+ vs V-                 (MEM, EF, Centiloids)
%     AxV_A+ V+ vs V- within A+       (MEM, EF, Centiloids)
%     AxV_A- V+ vs V- within A-       (MEM, EF, Centiloids)
%   1. bw_sensitivity (methodological repository): local-linear sw-LOESS
%      on the grid bw = 2, 3, 4, 6, 8 years, subject-level permutation
%      test (C.N_PERM permutations, seed C.SEED), start/end values and
%      slopes of every curve, and the design of every comparison
%      (calib_<C>.csv). Also the local-constant estimator at bw = 3, which
%      the calibrated simulation needs.
%   2. sim_framework('design', 'calibrated'): p_cal of every comparison
%      with C.N_REPS_CAL null replicates that reproduce its design and the
%      transition-age error of its cohort and transition (C.TAU_TABLE).
%   3. LaTeX tables.
%
%   Paper items (check against the final PDF)
%     Table 3     table3_AxV_p_pcal.tex / .csv
%     Table S2    tableS2_main_effects.tex
%     Table S5    tableS5_bw_AxV.tex
%     Tables S6-S7  tableS6_slopes_ADNI.tex, tableS7_slopes_NACC.tex
%   The A and V comparisons are those of the methodological paper; they
%   are reproduced here so that this repository is self-contained.
%
%   With C.REUSE_DTT_RESULTS (config.m) the outputs of experiments 3-4 of
%   the methodological repository are copied instead of recomputed
%   (about 2 h per cohort with 1000 permutations and 500 replicates).
%
%   Outputs: results/<mode>/exp3_kinematics_tests/
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

if nargin < 1, mode = 'real'; end
C = config(mode);
out = fullfile(C.resultsDir, 'exp3_kinematics_tests');
if ~exist(out, 'dir'), mkdir(out); end
diary(fullfile(out, 'log.txt'));  cleanup = onCleanup(@() diary('off'));

if ~isempty(C.REUSE_DTT_RESULTS)
    reuse(C, out);
else
    common = {'nPerm', C.N_PERM, 'seed', C.SEED, 'outDir', out, 'analyses', C.ANALYSES, ...
              'dataDir', C.dataDir, 'tauDir', C.tauDir, 'wmhThreshold', C.WMH_THRESHOLD};
    for c = 1:numel(C.cohorts)
        bw_sensitivity(C.cohorts{c}, 'estimator', 'linear', 'bwGrid', C.BW_GRID, ...
                       'exportCalib', true, common{:});
        bw_sensitivity(C.cohorts{c}, 'estimator', 'const', 'bwGrid', C.BW, common{:});
    end
    for c = 1:numel(C.cohorts)
        co = C.cohorts{c};
        obs = {fullfile(out, sprintf('bw_sensitivity_%s.csv', co)), ...
               fullfile(out, sprintf('bw_sensitivity_%s_ll.csv', co))};
        sim_framework('design', 'calibrated', 'calibFiles', {fullfile(out, sprintf('calib_%s.csv', co))}, ...
            'obsFiles', obs, 'tauTable', C.TAU_TABLE, 'nRepsCal', C.N_REPS_CAL, 'nPerm', C.N_PERM_CAL, ...
            'bw', C.BW, 'seed', C.SEED, 'bPlots', false, 'outDir', fullfile(out, sprintf('sim_out_%s', co)));
    end
end
write_kinematics_tables(out, out, C);
end


function reuse(C, out)
% Copy the outputs of the methodological repository (its experiments 3-4
% run with ANALYSES = {'A','V','AxV_A+','AxV_A-'}).
src3 = fullfile(C.REUSE_DTT_RESULTS, 'exp3_bandwidth');
src4 = fullfile(C.REUSE_DTT_RESULTS, 'exp4_calibrated_pvalues');
for c = 1:numel(C.cohorts)
    co = C.cohorts{c};
    for f = {sprintf('bw_sensitivity_%s_ll.csv', co), sprintf('bw_sensitivity_%s.csv', co), sprintf('calib_%s.csv', co)}
        copyfile(fullfile(src3, f{1}), fullfile(out, f{1}));
    end
    d = fullfile(out, sprintf('sim_out_%s', co));
    if ~exist(d, 'dir'), mkdir(d); end
    copyfile(fullfile(src4, sprintf('sim_out_%s', co), 'sim_results.csv'), fullfile(d, 'sim_results.csv'));
    T = readtable(fullfile(out, sprintf('bw_sensitivity_%s_ll.csv', co)), 'TextType', 'string');
    if ~any(T.analysis == "AxV_A+")
        error('exp3:reuse', ['%s has no A x V comparisons. Run the methodological repository with ' ...
            'ANALYSES = {''A'',''V'',''AxV_A+'',''AxV_A-''}, or leave C.REUSE_DTT_RESULTS empty.'], src3);
    end
end
fprintf('[exp3] Outputs copied from %s\n', C.REUSE_DTT_RESULTS);
end
