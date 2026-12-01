function T = load_ADNI_cross_table(dataDir, group, bLong)
% LOAD_ADNI_CROSS_TABLE
%   Loads ADNI_PET_amyloid.csv (or ADNI_PET_amyloid_long.csv, see
%   prepare/adni_prepare.m), restricts it to the
%   baseline (M == 0) row of each subject in the requested clinical
%   group, and returns a harmonized, cohort-agnostic table used by the
%   cross-sectional tables (Tables 2, 4-5 and S8-S12):
%
%     ID, Age, Sex_Female, APOE4_pos, Educ, CDRSB, MEM, EF, EF2, LAN, VS,
%     AmyloidStatus, WMH, Convert, ConvertTimeYears
%
%   T = LOAD_ADNI_CROSS_TABLE(dataDir, group)
%   T = LOAD_ADNI_CROSS_TABLE(dataDir, group, bLong)
%
%   INPUTS
%     dataDir : folder containing ADNI_PET_amyloid(.csv|_long.csv)
%     group   : 1 (CU: DX_bl in {CN,SMC}) | 2 (MCI: DX_bl in {EMCI,LMCI})
%     bLong   : 1 (default) -> reads ADNI_PET_amyloid_long.csv, i.e. only
%                subjects with a well-posed follow-up time (>= 2 visits;
%                this is the subject-level filter PREPARE_ADNI_AMYLOID
%                applies when called with bLong=1, and it is also what
%                the survival analysis effectively requires through its
%                own "Time > 0" filter). This matches the published
%                Tables 1-2 and S8-S12 numbers.
%               0 -> reads ADNI_PET_amyloid.csv (all subjects, including
%                those with a single visit and hence no defined
%                follow-up time)
%
%   Author: Carlos Platero (UPM), with the collaboration of Claude (Anthropic)
% -------------------------------------------------------------------------

if nargin < 3 || isempty(bLong)
    bLong = 1;
end
if bLong
    adniFile = fullfile(dataDir, 'ADNI_PET_amyloid_long.csv');
else
    adniFile = fullfile(dataDir, 'ADNI_PET_amyloid.csv');
end
if ~isfile(adniFile)
    error('load_ADNI_cross_table:missingFile', ...
        'CSV file not found: %s\nBuild it with prepare/run_prepare.m.', adniFile);
end

required = {'RID','M','DX_bl','AGE','PTGENDER','APOE4','PTEDUCAT','CDRSB_bl', ...
            'ADNI_MEM','ADNI_EF','ADNI_EF2','ADNI_LAN','ADNI_VS', ...
            'AMYLOID_STATUS_bl','WMH_bl','Convert','ConvertTime'};
% 'TextType','string' avoids cell-array "==" comparison issues with
% DX_bl / PTGENDER once these columns have been through readtable.
ADNI = readtable(adniFile, 'TextType', 'string');
missing = setdiff(required, ADNI.Properties.VariableNames);
if ~isempty(missing)
    error('load_ADNI_cross_table:missingColumns', ...
        ['ADNI_PET_amyloid.csv is missing the column(s): %s\n', ...
         'Rebuild it with prepare/run_prepare.m.'], strjoin(missing, ', '));
end

% Clinical group filter. Prefer 'ExportGroup' (1 = CU, 2 = MCI), written
% by prepare/adni_prepare.m; fall back to a direct DX_bl comparison.
if ismember('ExportGroup', ADNI.Properties.VariableNames)
    ADNI = ADNI(ADNI.ExportGroup == group, :);
else
    if group == 1
        mask_cog = ADNI.DX_bl == 'CN' | ADNI.DX_bl == 'SMC';
    else
        mask_cog = ADNI.DX_bl == 'EMCI' | ADNI.DX_bl == 'LMCI';
    end
    ADNI = ADNI(mask_cog, :);
end
ADNI = ADNI(ADNI.M == 0, :);

T = table;
T.ID              = ADNI.RID;
T.Age             = ADNI.AGE;
T.Sex_Female      = ADNI.PTGENDER == 'Female';
T.APOE4_pos       = ADNI.APOE4 > 0;
T.Educ            = ADNI.PTEDUCAT;
T.CDRSB           = ADNI.CDRSB_bl;
T.MEM             = ADNI.ADNI_MEM;
T.EF              = ADNI.ADNI_EF;
T.EF2             = ADNI.ADNI_EF2;
T.LAN             = ADNI.ADNI_LAN;
T.VS              = ADNI.ADNI_VS;
T.AmyloidStatus   = ADNI.AMYLOID_STATUS_bl;
T.WMH             = ADNI.WMH_bl;
T.Convert         = ADNI.Convert;
T.ConvertTimeYears = ADNI.ConvertTime / 12; % ADNI ConvertTime is a visit month code

end
