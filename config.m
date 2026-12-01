function C = config(mode)
%CONFIG  Paths and run settings of every experiment.
%
%   C = config('real')   ADNI and NACC files in data/, results in results/real/
%   C = config('demo')   synthetic files in data/demo/, results in results/demo/
%
%   The trajectory framework (sw-LOESS, permutation test, calibrated
%   p-value) is NOT copied here. It comes from the repository of the
%   methodological paper,
%       https://github.com/cplatero/disease-time-trajectories
%   which must be cloned next to this one (or set C.DTT_DIR below).
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

if nargin < 1 || isempty(mode), mode = 'real'; end
mode = lower(char(mode));
if ~any(strcmp(mode, {'real', 'demo'}))
    error('config:mode', 'mode must be ''real'' or ''demo''.');
end

C.mode = mode;
C.root = fileparts(mfilename('fullpath'));

% ---- Framework of the methodological paper (external dependency) -------
C.DTT_DIR = fullfile(C.root, '..', 'disease-time-trajectories');

% ---- Data ----------------------------------------------------------------
% Kinematics use the visit tables of the methodological repository
% (<COHORT>_<TRANSITION>.csv and tau/tau_<COHORT>_<TRANSITION>.csv).
% Baseline analyses use the tables described in data/README.md.
if strcmp(mode, 'real')
    C.dataDir = fullfile(C.root, 'data');
else
    C.dataDir = fullfile(C.root, 'data', 'demo');
end
C.tauDir     = fullfile(C.dataDir, 'tau');
C.resultsDir = fullfile(C.root, 'results', mode);
C.cohorts    = {'ADNI', 'NACC'};

% ---- Stratification thresholds (Sections 2.2-2.3 of the paper) ---------
C.CL_THRESHOLD  = 20;      % A+ : Centiloids > 20 (NACC kinematics, densities)
C.WMH_THRESHOLD = 10;      % V+ : WMH volume > 10 ml
C.MAX_FOLLOW_UP = 4;       % horizon of the conversion rates (years)

% ---- Kinematics (Section 3.2) --------------------------------------------
% A and V are the main effects (reproduced in Table S2); AxV_A+ and AxV_A-
% are V+ vs V- within each amyloid stratum (Table 3, Figs. 1-2).
C.ANALYSES = {'A', 'V', 'AxV_A+', 'AxV_A-'};
C.BW       = 3;
C.BW_GRID  = [2 3 4 6 8];
C.SEED     = 2026;

% Transition-age error of each cohort and transition (Section 3.2). These
% are the values of the methodological paper, so p_cal is reproduced.
C.TAU_TABLE = struct( ...
    'cohort',     {'ADNI',   'ADNI',    'NACC',   'NACC'}, ...
    'transition', {'CU2MCI', 'MCI2Dem', 'CU2MCI', 'MCI2Dem'}, ...
    'core',       {1.08,     1.11,      2.296979, 1.899399}, ...
    'tail',       {6.6,      5.1,       11.632146, 6.937098}, ...
    'pTail',      {0.15,     0.15,      0.15,     0.15});

% If the experiments 3-4 of the methodological repository were already run
% with C.ANALYSES = {'A','V','AxV_A+','AxV_A-'} (its default), their
% outputs can be reused instead of recomputed (about 2 h per cohort).
% Leave empty to recompute.
C.REUSE_DTT_RESULTS = '';   % e.g. fullfile(C.DTT_DIR, 'results', 'real')

% ---- Replicates and permutations -----------------------------------------
if strcmp(mode, 'real')
    C.N_PERM      = 1000;    % permutation test of the kinematics
    C.N_REPS_CAL  = 500;     % calibrated p-value
    C.N_PERM_CAL  = 500;
    C.N_BOOT_KM   = 2000;    % bootstrap CI of the 4-year conversion
    C.N_BOOT_DENS = 2000;    % bootstrap CI of the OVL
    C.N_PERM_DENS = 2000;    % permutation test of the OVL
    C.SHOW_CI     = true;    % subject-bootstrap bands of the trajectory figures
    C.CHECK_N     = true;    % compare the sample sizes with the paper
else
    C.N_PERM      = 199;
    C.N_REPS_CAL  = 40;
    C.N_PERM_CAL  = 99;
    C.N_BOOT_KM   = 200;
    C.N_BOOT_DENS = 200;
    C.N_PERM_DENS = 200;
    C.SHOW_CI     = false;
    C.CHECK_N     = false;
end

% ---- Paths ---------------------------------------------------------------
if ~exist(fullfile(C.DTT_DIR, 'src', 'bw_sensitivity.m'), 'file')
    error('config:dtt', ['The framework repository was not found in\n  %s\n' ...
        'Clone it next to this repository:\n' ...
        '  git clone https://github.com/cplatero/disease-time-trajectories.git\n' ...
        'or edit C.DTT_DIR in config.m.'], C.DTT_DIR);
end
onPath = strsplit(path, pathsep);
srcDirs = strsplit(genpath(fullfile(C.root, 'src')), pathsep);
for d = [srcDirs(~cellfun(@isempty, srcDirs)), {fullfile(C.root, 'experiments'), fullfile(C.DTT_DIR, 'src')}]
    if ~any(strcmp(onPath, d{1})), addpath(d{1}); end
end
if ~exist(C.resultsDir, 'dir'), mkdir(C.resultsDir); end
end
