function T = load_survival_table(dataDir, cohort, group)
%LOAD_SURVIVAL_TABLE  Baseline table with the conversion endpoint.
%
%   T = load_survival_table(dataDir, cohort, group)
%
%   cohort  'ADNI' | 'NACC'
%   group   1 (CU -> MCI) | 2 (MCI -> dementia)
%   T       one row per participant with Time (years from baseline to
%           conversion or to the last visit), Event (1 conversion,
%           0 censored), A (amyloid status at the synthetic baseline, 0/1
%           or NaN) and WMH (ml, synthetic baseline).
%
%   ADNI  ADNI_PET_amyloid.csv, Time = -onset/12 at the baseline row
%         (follow-up > 0), group from ExportGroup, row M == 0.
%   NACC  NACC_amyloid_WMH.csv, CensureTime > 0, Time = ConvertTime for
%         converters and CensureTime otherwise; UDS-3, age >= 60,
%         NACCUDSD_bl 1 or 3, first visit.
%   These are the loaders of survival_PET_WMH_ADNI_NACC.m and
%   survival_Interaction_ADNI_NACC.m of the original scripts, unchanged.
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

switch upper(cohort)
    case 'ADNI'
        f = fullfile(dataDir, 'ADNI_PET_amyloid.csv');
        if ~isfile(f), error('load_survival_table:file', 'Missing %s. Build it with prepare/run_prepare.m.', f); end
        A = readtable(f, 'TextType', 'string');
        A.Time = -A.onset / 12;
        A = A(A.Time > 0, :);
        A = A(A.ExportGroup == group & A.M == 0, :);
        T = table(A.RID, A.Time, A.Convert, A.AMYLOID_STATUS_bl, A.WMH_bl, ...
            'VariableNames', {'ID', 'Time', 'Event', 'A', 'WMH'});
    case 'NACC'
        f = fullfile(dataDir, 'NACC_amyloid_WMH.csv');
        if ~isfile(f), error('load_survival_table:file', 'Missing %s. Build it with prepare/run_prepare.m.', f); end
        N = readtable(f, 'TextType', 'string');
        N = N(N.CensureTime > 0, :);
        N.CensureTime(N.CONVERT == 1) = N.ConvertTime(N.CONVERT == 1);
        code = [1 3];
        m = N.FORMVER == 3 & N.NACCAGE >= 60 & N.NACCUDSD_bl == code(group) & N.NACCVNUM == 1;
        N = N(m, :);
        T = table(N.NACCID, N.CensureTime, N.CONVERT, N.AMYLPET_bl, N.WMH_bl, ...
            'VariableNames', {'ID', 'Time', 'Event', 'A', 'WMH'});
    otherwise
        error('load_survival_table:cohort', 'cohort must be ''ADNI'' or ''NACC''.');
end
end
