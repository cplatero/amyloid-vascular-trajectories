function T = load_NACC_cross_table(dataDir, group, bLong)
% LOAD_NACC_CROSS_TABLE
%   Loads NACC_amyloid_WMH.csv (see prepare/nacc_prepare.m),
%   restricts it to the baseline visit (NACCVNUM == 1) of each subject in
%   the requested clinical group, and returns a harmonized,
%   cohort-agnostic table used by the cross-sectional tables (Tables 2, 4-5 and S8-S12):
%
%     ID, Age, Sex_Female, APOE4_pos, Educ, CDRSB, MEM, EF, EF2, LAN, VS,
%     AmyloidStatus, WMH, Convert, ConvertTimeYears
%
%   EF2 and VS are set to NaN throughout: NACC's harmonized cognition
%   battery (PHC_MEM, PHC_EXF, PHC_LAN) has no second executive-function
%   score or visuospatial domain equivalent to ADNI's ADNI_EF2/ADNI_VS.
%
%   Out-of-range values are treated as missing (set to NaN) at load time,
%   matching the validity checks used throughout the original analysis:
%   Age in [18,120], Educ <= 36, CDRSB (CDRSUM) in [0,18], APOE4 valid
%   where NACCNE4S ~= 9 (9 = missing/unknown in NACC's coding).
%
%   T = LOAD_NACC_CROSS_TABLE(dataDir, group)
%   T = LOAD_NACC_CROSS_TABLE(dataDir, group, bLong)
%
%   INPUTS
%     dataDir : folder containing NACC_amyloid_WMH.csv
%     group   : 1 (CU: NACCUDSD_bl == 1) | 2 (MCI: NACCUDSD_bl == 3)
%     bLong   : 1 (default) -> keeps only subjects with CensureTime > 0,
%                i.e. a well-posed follow-up time (>= 2 visits). This is
%                the same "bLong" filter COGNITIONWU_AMYLOID_WMH_NACC.m
%                applies, and matches the published Tables 1-2 and S8-S12.
%               0 -> no follow-up-time restriction
%
%   Author: Carlos Platero (UPM), with the collaboration of Claude (Anthropic)
% -------------------------------------------------------------------------

if nargin < 3 || isempty(bLong)
    bLong = 1;
end

naccFile = fullfile(dataDir, 'NACC_amyloid_WMH.csv');
if ~isfile(naccFile)
    error('load_NACC_cross_table:missingFile', ...
        'CSV file not found: %s\nBuild it with prepare/run_prepare.m.', naccFile);
end

required = {'NACCID','NACCVNUM','FORMVER','NACCAGE','NACCUDSD_bl','CensureTime', ...
            'SEX','NACCNE4S','EDUC','CDRSUM', ...
            'PHC_MEM','PHC_EXF','PHC_LAN', ...
            'AMYLPET_bl','WMH_bl','CONVERT','ConvertTime'};
NACC = readtable(naccFile, 'TextType', 'string');
missing = setdiff(required, NACC.Properties.VariableNames);
if ~isempty(missing)
    error('load_NACC_cross_table:missingColumns', ...
        ['NACC_amyloid_WMH.csv is missing the column(s): %s\n', ...
         'Rebuild it with prepare/run_prepare.m.'], strjoin(missing, ', '));
end

if bLong
    NACC = NACC(NACC.CensureTime > 0, :);
end

mask_uds = NACC.FORMVER == 3 & NACC.NACCAGE >= 60;
if group == 1
    mask_cog = mask_uds & (NACC.NACCUDSD_bl == 1);
else
    mask_cog = mask_uds & (NACC.NACCUDSD_bl == 3);
end
NACC = NACC(mask_cog & NACC.NACCVNUM == 1, :);

% Out-of-range -> missing
Age = NACC.NACCAGE;
Age(Age < 18 | Age > 120) = NaN;

Educ = NACC.EDUC;
Educ(Educ > 36) = NaN;

CDRSB = NACC.CDRSUM;
CDRSB(CDRSB < 0 | CDRSB > 18) = NaN;

APOE4_pos = double(NACC.NACCNE4S > 0);
APOE4_pos(NACC.NACCNE4S == 9) = NaN; % 9 = missing/unknown in NACC's coding

T = table;
T.ID               = NACC.NACCID;
T.Age              = Age;
T.Sex_Female        = NACC.SEX == 2;
T.APOE4_pos         = APOE4_pos;
T.Educ              = Educ;
T.CDRSB             = CDRSB;
T.MEM               = NACC.PHC_MEM;
T.EF                = NACC.PHC_EXF;
T.EF2               = nan(height(NACC), 1); % not available in NACC's harmonized battery
T.LAN               = NACC.PHC_LAN;
T.VS                = nan(height(NACC), 1); % not available in NACC's harmonized battery
T.AmyloidStatus     = NACC.AMYLPET_bl;
T.WMH               = NACC.WMH_bl;
T.Convert           = NACC.CONVERT;
T.ConvertTimeYears  = NACC.ConvertTime; % NACC's ConvertTime is already in years

end
