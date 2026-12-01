function dpm_prepare(P, outDir)
%DPM_PREPARE  Inputs of experiments 3-4 that come from the DPM pipeline.
%
%   dpm_prepare(P, outDir)
%
%   1. Transition ages (P.DPM.transitionAge), one file per cohort and
%      transition:
%          <outDir>/tau/tau_ADNI_CU2MCI.csv     <- age_onset_leaspy578_preAD.mat
%          <outDir>/tau/tau_ADNI_MCI2Dem.csv    <- age_onset_leaspy_MCI2AD_7_8.mat
%          <outDir>/tau/tau_NACC_CU2MCI.csv     <- age_onset_NACC_CU2MCI_2_3_4_13.mat
%          <outDir>/tau/tau_NACC_MCI2Dem.csv    <- age_onset_NACC_MCI2Dem_1_2_3_13.mat
%      Columns ID, tau_1 ... tau_10: the age (years) at which each of the
%      10 Leaspy models places the clinical event of the participant
%      (tau-hat in the methodological repository, whose load_cohort reads
%      these names). Inf is written as NaN, and participants without any
%      estimate are removed (export_tau_csv of that repository).
%   2. NACC kinematic visit tables (P.DPM.naccVisits):
%          <outDir>/NACC_CU2MCI.csv, <outDir>/NACC_MCI2Dem.csv
%      from the nacc_long tables of the DPM pipeline (export_NACC_csv of
%      that repository): ClinGroup from (group, CONVERT), (0,0) stable,
%      (0,1) converter, (1,0) next stage; A_bl = CENTILOIDS_bl >
%      P.DPM.clThreshold (NaN without Centiloids); onset_age_clin only for
%      converters.
%   The ADNI kinematic tables are written by adni_prepare.
%
%   The transition-age files hold one derived value per participant ID:
%   do not publish them until you have checked that the ADNI and NACC Data
%   Use Agreements allow it (data/tau/*.csv is in .gitignore).
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

dpmDir = P.DPM.dir;
if ~is_absolute(dpmDir), dpmDir = fullfile(P.SRC, dpmDir); end
if ~exist(dpmDir, 'dir')
    error('dpm_prepare:dir', 'DPM folder not found: %s (P.DPM.dir in prepare_config.m).', dpmDir);
end
tauDir = fullfile(outDir, 'tau');
if ~exist(tauDir, 'dir'), mkdir(tauDir); end

%% 1. Transition ages
for k = 1:numel(P.DPM.transitionAge)
    s = P.DPM.transitionAge(k);
    out = fullfile(tauDir, sprintf('tau_%s_%s.csv', s.cohort, s.transition));
    [ID, X] = read_transition_age(dpmDir, s.file);
    X(isinf(X)) = NaN;
    keep = ~all(isnan(X), 2);
    T = array2table([ID(keep), X(keep, :)], 'VariableNames', ...
        [{'ID'}, arrayfun(@(j) sprintf('tau_%d', j), 1:size(X, 2), 'UniformOutput', false)]);
    writetable(T, out);
    fprintf('[DPM] %-38s -> %s: %d participants, %d models\n', s.file, out, height(T), size(X, 2));
    if size(X, 2) ~= 10
        warning('dpm_prepare:models', '%s: %d estimates per participant (the paper uses 10).', s.file, size(X, 2));
    end
end

%% 2. NACC kinematic visit tables
SV = [0 0; 0 1; 1 0];                      % (group, CONVERT) of ClinGroup 1..3
for g = 1:numel(P.DPM.naccVisits)
    s = P.DPM.naccVisits(g);
    nl = read_source(dpmDir, s.file, 'nacc_long');
    col = @(name) double(nl.(name)(:));
    grp = col('group');  conv = col('CONVERT');
    ClinGroup = nan(size(grp));
    for k = 1:3
        ClinGroup(grp == SV(k, 1) & conv == SV(k, 2)) = k;
    end
    CLbl = col('CENTILOIDS_bl');
    A_bl = double(CLbl > P.DPM.clThreshold);
    A_bl(isnan(CLbl)) = NaN;
    onset = col('onset_age_clin');
    onset(ClinGroup ~= 2) = NaN;
    T = table(col('ID'), col('AGE_visit'), ClinGroup, col('MEM'), col('EF'), ...
              col('CENTILOIDS'), col('WMH'), A_bl, CLbl, col('WMH_bl'), onset, ...
              'VariableNames', {'ID', 'AGE_visit', 'ClinGroup', 'MEM', 'EF', ...
              'CENTILOIDS', 'WMH', 'A_bl', 'CENTILOIDS_bl', 'WMH_bl', 'onset_age_clin'});
    f = fullfile(outDir, sprintf('NACC_%s.csv', s.transition));
    writetable(T, f);
    fprintf('[DPM] %s: %d visits, ClinGroup 1/2/3 = %d/%d/%d participants\n', f, height(T), ...
        numel(unique(T.ID(T.ClinGroup == 1))), numel(unique(T.ID(T.ClinGroup == 2))), ...
        numel(unique(T.ID(T.ClinGroup == 3))));
end
end


function [ID, X] = read_transition_age(dpmDir, file)
[~, ~, ext] = fileparts(file);
if strcmpi(ext, '.mat')
    A = double(read_source(dpmDir, file, 'age_onset'));
    ID = A(:, 1);  X = A(:, 2:end);
    return
end
R = read_source(dpmDir, file);
vn = R.Properties.VariableNames;
if ~ismember('ID', vn)
    error('dpm_prepare:layout', '%s: column ID not found.', file);
end
ageCol = intersect({'age', 'tau'}, vn);
if ismember('model', vn) && ~isempty(ageCol)                   % long layout
    [ID, ~, gi] = unique(double(R.ID));
    [mo, ~, gm] = unique(double(R.model));
    X = nan(numel(ID), numel(mo));
    X(sub2ind(size(X), gi, gm)) = double(R.(ageCol{1}));
else                                                           % wide layout
    ID = double(R.ID);
    X = double(R{:, setdiff(vn, {'ID'}, 'stable')});
end
end


function tf = is_absolute(p)
p = char(p);
tf = ~isempty(p) && (p(1) == '/' || p(1) == '\' || (numel(p) > 1 && p(2) == ':'));
end
