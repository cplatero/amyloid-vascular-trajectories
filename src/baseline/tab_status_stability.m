function resumen = tab_status_stability(group, biomarkerType, cohort, bLong, bVerbose, dataDir)
% TAB_STATUS_STABILITY
%   Reproduces one row of the manuscript table "Test density and
%   stability of amyloid-PET and WMH biomarkers" (Table 1), for a
%   user-selected clinical group, biomarker and cohort.
%
%
%   resumen = TAB_STATUS_STABILITY(group, biomarkerType, cohort, bLong)
%   resumen = TAB_STATUS_STABILITY(group, biomarkerType, cohort, bLong, bVerbose)
%   resumen = TAB_STATUS_STABILITY(group, biomarkerType, cohort, bLong, bVerbose, dataDir)
%
%   INPUTS
%     group         : 1 (CU) | 2 (MCI)
%     biomarkerType : 'PET' (amyloid PET) | 'WMH'
%     cohort        : 'ADNI' | 'NACC'
%     bLong         : 0 -> all subjects (default)
%                     1 -> subjects with at least two visits only
%                          (for ADNI this reads the separate "_long" CSV,
%                          see CONVERT_ADNI_TO_CSV; for NACC this filters
%                          the loaded table on CensureTime > 0)
%     bVerbose      : 1 -> print a formatted summary and a ready-to-paste
%                          LaTeX row (default)
%                     0 -> silent, only returns "resumen"
%     dataDir       : folder containing the CSV files (default: './data')
%
%   REQUIRED INPUT FILES (under dataDir)
%     ADNI_PET_amyloid.csv, ADNI_PET_amyloid_long.csv
%     ADNI_WMH.csv,         ADNI_WMH_long.csv
%     NACC_amyloid_WMH.csv
%
%   OUTPUT
%     resumen (struct), one row of Table 1:
%       n              - number of patients
%       nTests         - number of valid biomarker tests (visits)
%       meanTestsPerPt - mean number of tests per patient (v/p)
%       pct1Visit      - %% of patients with exactly 1 visit
%       pctGE4Visits   - %% of patients with >= 4 visits
%       pctStable      - %% of patients whose biomarker status never
%                        changes with respect to baseline
%       pctProgressor  - %% of patients who convert negative -> positive
%       pctReversor    - %% of patients who revert positive -> negative
%       visitFrequency - table with the distribution of visits/patient
%       latexRow       - ready-to-paste LaTeX row, e.g.
%                        "& ADNI CU & 607 & 1655 & 2.73 & 17.96 & 23.88 & 87.15 & 11.04 & 1.81 \\"
%
%   EXAMPLES
%     tab_status_stability(1,'PET','ADNI',1);   % ADNI, CU,  amyloid-PET
%     tab_status_stability(2,'WMH','NACC',1);   % NACC, MCI, WMH
%
%
%   Author: Carlos Platero (UPM), with the collaboration of Claude (Anthropic)
% -------------------------------------------------------------------------


if nargin < 4 || isempty(bLong),    bLong = 0;       end
if nargin < 5 || isempty(bVerbose), bVerbose = 1;    end
if nargin < 6 || isempty(dataDir),  dataDir = fullfile('data'); end

if ~ismember(group, [1 2])
    error('tab_status_stability:group', ...
        '"group" must be 1 (CU) or 2 (MCI).');
end
if ~ismember(biomarkerType, {'PET','WMH'})
    error('tab_status_stability:biomarkerType', ...
        '"biomarkerType" must be ''PET'' or ''WMH''.');
end
if ~ismember(cohort, {'ADNI','NACC'})
    error('tab_status_stability:cohort', ...
        '"cohort" must be ''ADNI'' or ''NACC''.');
end

clinical_class = ["CU"; "MCI"];
strGroup = clinical_class(group);

% ---------------------------------------------------------------
% 1) Load and filter the biomarker table (from CSV, ./data)
% ---------------------------------------------------------------
if strcmp(cohort, 'ADNI')

    if strcmp(biomarkerType, 'PET')
        baseName = 'ADNI_PET_amyloid';
    else
        baseName = 'ADNI_WMH';
    end
    if bLong
        baseName = [baseName '_long'];
    end
    adniFile = fullfile(dataDir, [baseName '.csv']);
    if ~isfile(adniFile)
        error('tab_status_stability:missingFile', ...
            'CSV file not found: %s\nBuild it with prepare/run_prepare.m.', adniFile);
    end

    ADNI = readtable(adniFile);
    ADNI = ADNI(ADNI.ExportGroup == group, :);

    if strcmp(biomarkerType, 'PET')
        mask = (ADNI.AMYLOID_STATUS == 0 | ADNI.AMYLOID_STATUS == 1);
    elseif strcmp(biomarkerType, 'WMH')
        mask = ~isnan(ADNI.TOTAL_WMH);
    end
    tlb = ADNI(mask, :);

elseif strcmp(cohort, 'NACC')

    naccFile = fullfile(dataDir, 'NACC_amyloid_WMH.csv');
    if ~isfile(naccFile)
        error('tab_status_stability:missingFile', ...
            'CSV file not found: %s\nBuild it with prepare/run_prepare.m.', naccFile);
    end

    % 'TextType','string' is required here: NACCID is stored as text
    % ('NACCxxxxxx'); by default readtable would import it as a cell
    % array of char, which does not support the "==" comparisons used
    % below in analyze_biomarker.
    NACC = readtable(naccFile, 'TextType', 'string');
    NACC.Properties.VariableNames{'NACCID'} = 'RID';

    if bLong
        NACC = NACC(NACC.CensureTime > 0, :);
    end

    mask_UDS = NACC.FORMVER == 3 & NACC.NACCAGE >= 60;
    if group == 1
        mask_cog = mask_UDS & (NACC.NACCUDSD_bl == 1);
    else % group == 2
        mask_cog = mask_UDS & (NACC.NACCUDSD_bl == 3);
    end
    NACC = NACC(mask_cog, :);

    [NACC, ~] = sortrows(NACC, {'RID','NACCVNUM'});

    % keep only subjects with a valid baseline biomarker value
    NACC_bl = NACC(NACC.NACCVNUM == 1, :);
    if strcmp(biomarkerType, 'PET')
        RID = unique(NACC_bl.RID(~isnan(NACC_bl.AMYLPET_bl)));
    elseif strcmp(biomarkerType, 'WMH')
        RID = unique(NACC_bl.RID(~isnan(NACC_bl.WMH_bl)));
    end
    NACC = filter_by_RID(NACC, RID);

    if strcmp(biomarkerType, 'PET')
        mask = (NACC.AMYLPET == 1 | NACC.AMYLPET == 0);
    elseif strcmp(biomarkerType, 'WMH')
        mask = ~isnan(NACC.PHC_WMHVOL_Harmonized);
    end
    tlb = NACC(mask, :);

end

% ---------------------------------------------------------------
% 2) Per-patient analysis
% ---------------------------------------------------------------
resumen = analyze_biomarker(tlb, cohort, biomarkerType, strGroup, bVerbose);

end

% =========================================================================
function T_filt = filter_by_RID(T, RIDlist)
    if ~istable(T)
        error('T must be a table.');
    end
    if ~ismember('RID', T.Properties.VariableNames)
        error('T does not contain a column named RID.');
    end
    idx = ismember(T.RID, RIDlist);
    T_filt = T(idx, :);
end

% =========================================================================
function resumen = analyze_biomarker(T, cohort, biomarkerType, strGroup, bVerbose)

    RIDlist     = unique(T.RID);
    numPatients = numel(RIDlist);
    numTests    = size(T, 1);

    visitsPerPatient = zeros(numPatients, 1);
    isStable         = false(numPatients, 1);
    isProgressor     = false(numPatients, 1);
    isReversor       = false(numPatients, 1);

    th_WMH = 10; % ml

    for i = 1:numPatients
        currentID   = RIDlist(i);
        patientData = T(T.RID == currentID, :);

        if strcmp(cohort, 'ADNI')
            patientData = sortrows(patientData, 'M');
            if strcmp(biomarkerType, 'PET')
                status   = patientData.AMYLOID_STATUS;
                baseline = patientData.AMYLOID_STATUS_bl;
            elseif strcmp(biomarkerType, 'WMH')
                status   = patientData.TOTAL_WMH > th_WMH;
                baseline = patientData.WMH_bl    > th_WMH;
            end
        elseif strcmp(cohort, 'NACC')
            patientData = sortrows(patientData, 'NACCVNUM');
            if strcmp(biomarkerType, 'PET')
                status   = patientData.AMYLPET;
                baseline = patientData.AMYLPET_bl;
                validMask = ~isnan(status);
                if sum(validMask) > 0
                    status   = status(validMask);
                    baseline = baseline(validMask);
                else
                    baseline = baseline(1);
                    status   = baseline;
                    fprintf('Warning: no valid follow-up value for RID %s\n', string(currentID));
                end
            elseif strcmp(biomarkerType, 'WMH')
                status   = patientData.PHC_WMHVOL_Harmonized > th_WMH;
                baseline = patientData.WMH_bl > th_WMH;
            end
        end

        visitsPerPatient(i) = length(status);
        isStable(i) = all(status == baseline);

        try
            if baseline(1) == 0 && any(status == 1)
                isProgressor(i) = true;
            end
        catch
            fprintf('Warning: could not evaluate progression for patient %s\n', string(currentID));
        end

        if baseline(1) == 1 && any(status == 0)
            isReversor(i) = true;
        end
    end

    resumen.n              = numPatients;
    resumen.nTests         = numTests;
    resumen.meanTestsPerPt = numTests / numPatients;
    resumen.pct1Visit      = sum(visitsPerPatient == 1)  / numPatients * 100;
    resumen.pctGE4Visits   = sum(visitsPerPatient >= 4)  / numPatients * 100;
    resumen.pctStable      = sum(isStable)     / numPatients * 100;
    resumen.pctProgressor  = sum(isProgressor) / numPatients * 100;
    resumen.pctReversor    = sum(isReversor)   / numPatients * 100;

    [counts, values] = groupcounts(visitsPerPatient);
    resumen.visitFrequency = table(values, counts, counts / numPatients * 100, ...
        'VariableNames', {'NumVisits','NumPatients','Frequency'});

    resumen.latexRow = sprintf('  & %s %s & %d & %d & %.2f & %.2f & %.2f & %.2f & %.2f & %.2f \\\\', ...
        cohort, strGroup, resumen.n, resumen.nTests, resumen.meanTestsPerPt, ...
        resumen.pct1Visit, resumen.pctGE4Visits, resumen.pctStable, ...
        resumen.pctProgressor, resumen.pctReversor);

    if bVerbose
        fprintf('--- %s status analysis (%s, %s) ---\n', biomarkerType, cohort, strGroup);
        fprintf('n = %d patients, %d tests, %.2f tests/patient\n', ...
            resumen.n, resumen.nTests, resumen.meanTestsPerPt);
        fprintf('Distribution of visits per patient:\n');
        disp(resumen.visitFrequency);
        fprintf('1 visit: %.2f%%   >=4 visits: %.2f%%\n', resumen.pct1Visit, resumen.pctGE4Visits);
        fprintf('Stable: %.2f%%   Progressor: %.2f%%   Reversor: %.2f%%\n', ...
            resumen.pctStable, resumen.pctProgressor, resumen.pctReversor);
        fprintf('LaTeX row:\n%s\n\n', resumen.latexRow);
    end

end
