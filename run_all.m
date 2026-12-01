function run_all(mode, steps)
%RUN_ALL  Reproduce every table and figure of the clinical paper, in order.
%
%   run_all('demo')          synthetic data, a few minutes, no data access needed
%   run_all('real')          ADNI and NACC (needs the CSV files of data/)
%   run_all('real', [5 6])   only some experiments
%
%   1  exp1_status_stability     scan density and stability of A and V status (Table 1)
%   2  exp2_subpopulations       subpopulations by biomarker availability (Table 2)
%   3  exp3_kinematics_tests     permutation tests, p_cal and bandwidth (Table 3; Tables S2, S5-S7)
%   4  exp4_kinematics_figures   A x V trajectories (Figs. 1-2; Tables S3-S4)
%   5  exp5_cross_sectional      baseline comparisons by A and V status (Tables 4-5; Tables S8-S12)
%   6  exp6_regression           regression with an A x V term (Tables S13-S16)
%   7  exp7_survival             Kaplan-Meier conversion (Fig. 3; Tables S17-S18)
%   8  exp8_distributions        Centiloid and WMH densities, ADNI vs NACC (Figs. 4-5; Table 6)
%
%   Experiment 4 uses the outputs of 3. The other experiments are
%   independent. Results are written to results/<mode>/.
%   In 'demo' mode the synthetic data are created first.
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

if nargin < 1, mode = 'demo'; end
if nargin < 2, steps = 1:8; end
C = config(mode);
if strcmp(C.mode, 'demo')
    if ~exist(fullfile(C.dataDir, 'ADNI_CU2MCI.csv'), 'file')
        make_demo_data(C.dataDir, C.tauDir);           % kinematics (framework repository)
    end
    if ~exist(fullfile(C.dataDir, 'NACC_amyloid_WMH.csv'), 'file')
        make_demo_baseline(C.dataDir);                 % baseline tables (this repository)
    end
end
if any(ismember(steps, [3 4]))
    miss = {};
    for co = {'ADNI', 'NACC'}
        for tr = {'CU2MCI', 'MCI2Dem'}
            f = {fullfile(C.dataDir, sprintf('%s_%s.csv', co{1}, tr{1})), ...
                 fullfile(C.tauDir, sprintf('tau_%s_%s.csv', co{1}, tr{1}))};
            miss = [miss, f(~cellfun(@(x) exist(x, 'file') == 2, f))]; %#ok<AGROW>
        end
    end
    if ~isempty(miss)
        error('run_all:kinematics', ['Experiments 3-4 need the kinematic visit tables and the ' ...
            'transition ages of the DPM. Missing:\n  %s\nBuild them with prepare/run_prepare.m ' ...
            '(P.DPM in prepare_config.m), or run run_all(''%s'', [1 2 5 6 7 8]).'], ...
            strjoin(miss, '\n  '), C.mode);
    end
end
fprintf('\n=== run_all (%s): results in %s ===\n', C.mode, C.resultsDir);
EXP = {@exp1_status_stability, @exp2_subpopulations, @exp3_kinematics_tests, ...
       @exp4_kinematics_figures, @exp5_cross_sectional, @exp6_regression, ...
       @exp7_survival, @exp8_distributions};
for k = steps(:)'
    fprintf('\n=== Experiment %d: %s ===\n', k, func2str(EXP{k}));
    t0 = tic;
    EXP{k}(mode);
    fprintf('=== Experiment %d done in %.1f min ===\n', k, toc(t0) / 60);
end
end
