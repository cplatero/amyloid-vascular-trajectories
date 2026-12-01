function P = prepare_config()
%PREPARE_CONFIG  Source files from which run_prepare builds data/*.csv.
%
%   Edit this file only. Every path is relative to P.SRC (or absolute).
%   Each source can be given in the format in which it is distributed:
%     ADNI  CSV files downloaded from LONI (ADNIMERGE, UC Berkeley amyloid
%           PET, UW neuropsychological summary scores, UC Davis WMH), or
%           the MATLAB/Excel copies of the original scripts (.mat/.xlsx).
%           The reader is chosen by the file extension, so both can be
%           mixed.
%     NACC  'author' : the derived MATLAB tables of the original scripts
%                      (NACC_260306.mat, ...).
%           'raw'    : the files NACC sends to the investigator, i.e. the
%                      UDS table of all visits (about 1000 columns) and the
%                      ADSP-PHC harmonized files (cognition, amyloid PET,
%                      WMH). Columns are mapped in P.NACC.raw.cols.
%   Besides the cohort files, experiments 3-4 need the outputs of the
%   disease progression models (DPM, Leaspy): the transition ages of each
%   participant and the NACC longitudinal tables (P.DPM below).
%   The published numbers were obtained with the 'author' NACC tables and
%   the ADNI .mat/.xlsx files. The other routes rebuild the same tables
%   and must be checked with check_prepared_data (expected sample sizes).
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

P.SRC    = fullfile('..', 'data_raw');       % <-- folder with the source files (the original ../data)
P.OUT    = '';                               % '' = <repo>/data

%% ---- ADNI ---------------------------------------------------------------
% LONI names change with the download date: a wildcard picks the most
% recent match (e.g. 'ADNIMERGE*.csv').
P.ADNI.merge   = 'ADNIMERGE_250321.mat';        % or 'ADNIMERGE*.csv'      (LONI: Study Data > ADNIMERGE)
P.ADNI.uw      = 'uwnpsychsum.xlsx';            % or 'UWNPSYCHSUM*.csv'    (LONI: Neuropsychological > UW summary scores)
P.ADNI.wmh     = 'ucd_wmh_data.xlsx';           % or 'UCD_WMH*.csv'        (LONI: MR Image Analysis > UC Davis WMH)
% Amyloid PET. The baseline analyses of the paper used PET_Amyloid_ADNI.mat
% and the kinematics PET_Amyloid_ADNI_260224.mat (a later export of the
% same UC Berkeley table). With LONI, give the same CSV to both.
P.ADNI.petBaseline   = 'PET_Amyloid_ADNI.mat';         % or 'UCBERKELEY_AMY_6MM*.csv'
P.ADNI.petKinematics = 'PET_Amyloid_ADNI_260224.mat';  % or 'UCBERKELEY_AMY_6MM*.csv'
% Centiloids at the synthetic baseline (density analysis, regression)
P.ADNI.petCentiloids = 'PET_Amyloid_ADNI_260224.mat';  % or 'UCBERKELEY_AMY_6MM*.csv'
% Visit code of the UW and PET CSV files used to compute the month M
P.ADNI.uwVisitCol  = 'VISCODE';      % the original scripts used VISCODE
P.ADNI.petVisitCol = 'VISCODE2';     % UC Berkeley CSV only (the .mat has M)
P.ADNI.petQC       = '';             % e.g. 'qc_flag': keep rows with value > 0 ('' = no filter)

%% ---- NACC ---------------------------------------------------------------
P.NACC.mode = 'author';              % 'author' | 'raw'

% 'author': derived tables of the original scripts
P.NACC.author.visits      = 'NACC_260306.mat';   % variable NACC: all visits and derived columns
P.NACC.author.centiloids  = 'NACC_260324.mat';   % variable NACC: Centiloids_bl
P.NACC.author.visitsDensity = 'NACC_260224.mat'; % visits used to assign the diagnosis to each PET
P.NACC.author.pet         = fullfile('Imaging_PET', 'NACC_ADSP_PHC_Amyloid_Simple_2024.csv');

% 'raw': files received from NACC
P.NACC.raw.uds        = 'investigator_nacc*.csv';                 % UDS, all visits
P.NACC.raw.cognition  = 'NACC_ADSP_PHC_Cognition*.csv';           % PHC_MEM, PHC_EXF, PHC_LAN
P.NACC.raw.pet        = fullfile('Imaging_PET', 'NACC_ADSP_PHC_Amyloid_Simple_2024.csv');
P.NACC.raw.wmh        = 'NACC_ADSP_PHC_*WMH*.csv';                % PHC_WMHVOL_Harmonized
P.NACC.raw.maxAgeDiff = 0.6;     % years: a PET/MRI/cognition record is assigned to the closest visit
% Column names of the raw files. Change them if your release differs.
P.NACC.raw.cols = struct( ...
    'id',       'NACCID', ...
    'visit',    'NACCVNUM', ...
    'age',      'NACCAGE', ...
    'visitYr',  'VISITYR', 'visitMo', 'VISITMO', 'visitDay', 'VISITDAY', ...
    'birthYr',  'BIRTHYR', 'birthMo', 'BIRTHMO', ...
    'formver',  'FORMVER', ...
    'udsd',     'NACCUDSD', ...
    'sex',      'SEX', ...
    'apoe',     'NACCNE4S', ...
    'educ',     'EDUC', ...
    'cdrsum',   'CDRSUM', ...
    'amylpet',  'AMYLPET', ...
    'cogAge',   'PHC_Age_Cognition', ...   % age column of the cognition file (if no visit column)
    'mem',      'PHC_MEM', 'exf', 'PHC_EXF', 'lan', 'PHC_LAN', ...
    'petAge',   'PHC_Age_PET', 'cl', 'PHC_CENTILOIDS', ...
    'mriAge',   'PHC_Age_MRI', 'wmh', 'PHC_WMHVOL_Harmonized');
% Conversion rule of the raw route. 'transition' (default): a CU participant
% converts when the last diagnosis is MCI or dementia, and an MCI
% participant when it is dementia; MCI participants whose last diagnosis
% is CU are removed (the rule of the ADNI scripts). 'firstLast': any
% difference between the first and last diagnosis (getConvert_NACC).
P.NACC.raw.convertRule = 'transition';

%% ---- Disease progression models (experiments 3-4) ----------------------
% Outputs of the DPM pipeline (preAD_DPM), originally in
% ../data/historia_natural. Paths relative to P.SRC (or absolute).
P.DPM.dir = 'historia_natural';

% Transition ages: age at which each DPM places the clinical event of each
% participant, 10 Leaspy models (matrix age_onset: ID in column 1,
% estimates in columns 2:11). They are written to data/tau/, the name
% read by load_cohort of the methodological repository (tau-hat = the
% estimated transition age). A Leaspy CSV is also accepted: wide (ID and
% one column per model) or long (ID, model, age).
P.DPM.transitionAge = struct( ...
    'cohort',     {'ADNI', 'ADNI', 'NACC', 'NACC'}, ...
    'transition', {'CU2MCI', 'MCI2Dem', 'CU2MCI', 'MCI2Dem'}, ...
    'file',       {'age_onset_leaspy578_preAD.mat', 'age_onset_leaspy_MCI2AD_7_8.mat', ...
                   'age_onset_NACC_CU2MCI_2_3_4_13.mat', 'age_onset_NACC_MCI2Dem_1_2_3_13.mat'});

% NACC longitudinal tables of each transition (variable nacc_long), with
% the participants and visits used to train the NACC DPMs. The ADNI
% kinematic tables are built from the ADNI sources above.
P.DPM.naccVisits = struct( ...
    'transition', {'CU2MCI', 'MCI2Dem'}, ...
    'file',       {'nacc_long_NACC_CU2MCI_2_3_4_13.mat', 'nacc_long_NACC_MCI2Dem_1_2_3_13.mat'});
P.DPM.clThreshold = 20;    % NACC A+ on CENTILOIDS_bl (Centiloids)
end
