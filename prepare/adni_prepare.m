function adni_prepare(P, outDir)
%ADNI_PREPARE  Build the ADNI tables of data/ from LONI or author files.
%
%   adni_prepare(P, outDir)
%
%   It reproduces the pipeline of the original scripts
%   (prepare_ADNI_Amyloid with getDataADNIMERGE_v1_3b), in which
%     1. ADNIMERGE visits with a valid diagnosis are kept, and each
%        participant gets Convert, ConvertTime (months of the first visit
%        with the new diagnosis) and onset (months from the transition,
%        or from the last visit if there is no transition), with the
%        functions convertTime_* of prepare/adni_aux (unchanged). MCI
%        participants whose last diagnosis is CN are removed.
%     2. The UW composite scores (ADNI_MEM, ADNI_EF, ADNI_EF2, ADNI_LAN,
%        ADNI_VS), the UC Berkeley amyloid PET (AMYLOID_STATUS,
%        CENTILOIDS) and the UC Davis WMH volume (TOTAL_WMH; duplicated
%        visits resolved by date coherence) are joined by (RID, M).
%     3. The synthetic baseline of each marker is its first valid value:
%        AMYLOID_STATUS_bl, CENTILOIDS_bl and WMH_bl.
%   Baseline groups (Tables 1-2, 4-5, S8-S18): CU = CN + SMC,
%   MCI = EMCI + LMCI. Long version: participants with follow-up time > 0
%   (at least two visits with diagnosis).
%   Kinematic groups (Figs. 1-2, Table 3): CU->MCI = CN + SMC + stable
%   MCI; MCI->dementia = EMCI + LMCI + AD.
%
%   Outputs (outDir)
%     ADNI_PET_amyloid.csv, ADNI_PET_amyloid_long.csv   baseline visits
%     ADNI_WMH.csv, ADNI_WMH_long.csv                   same tables (*)
%     ADNI_density_amyloid.csv, ADNI_density_wmh.csv    one row per participant
%     ADNI_CU2MCI.csv, ADNI_MCI2Dem.csv                 kinematics (experiments 3-4)
%   (*) The original scripts read the same prepared table for PET and
%   WMH. The two names are kept so that both readers work unchanged.
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

if ~exist(outDir, 'dir'), mkdir(outDir); end
S = read_adni_sources(P);

%% 1-2. Visits with conversion and the joined markers
V = conversion_table(S.MERGE);
fprintf('[ADNI] visits with diagnosis: %d (%d participants)\n', height(V), numel(unique(V.RID)));

%% Baseline tables
B = join_markers(V, S.UW, S.PETb, S.WMH);
B.CENTILOIDS_bl = lookup(B.RID, S.CLbl.RID, S.CLbl.CL_bl);
B.ExportGroup = nan(height(B), 1);
B.ExportGroup(B.DX_bl == "CN" | B.DX_bl == "SMC") = 1;
B.ExportGroup(B.DX_bl == "EMCI" | B.DX_bl == "LMCI") = 2;
B = B(~isnan(B.ExportGroup), :);
cols = {'RID', 'M', 'DX_bl', 'DX', 'AGE', 'PTGENDER', 'APOE4', 'PTEDUCAT', 'CDRSB_bl', ...
        'ADNI_MEM', 'ADNI_EF', 'ADNI_EF2', 'ADNI_LAN', 'ADNI_VS', ...
        'AMYLOID_STATUS', 'AMYLOID_STATUS_bl', 'CENTILOIDS', 'CENTILOIDS_bl', ...
        'TOTAL_WMH', 'WMH_bl', 'Convert', 'ConvertTime', 'onset', 'stMCI', 'ExportGroup'};
B = B(:, cols);
B.DX_bl = string(B.DX_bl);  B.DX = string(B.DX);  B.PTGENDER = string(B.PTGENDER);
long = follow_up_long(V);
L = B(ismember(B.RID, long), :);
for nm = {'ADNI_PET_amyloid', 'ADNI_WMH'}
    write(B, fullfile(outDir, [nm{1} '.csv']));
    write(L, fullfile(outDir, [nm{1} '_long.csv']));
end
report_baseline(L);

%% Density sets (one row per participant)
write_density(L, S, outDir);

%% Kinematic tables (methodological repository layout)
% Same pipeline with the PET export of the DPM (P.ADNI.petKinematics) and
% the groups of the kinematics; export_ADNI_csv of the methodological
% repository.
K = join_markers(V, S.UW, S.PETk, S.WMH);
K.CENTILOIDS_bl = first_valid_by_subject(K.RID, K.M, K.CENTILOIDS);
write_kinematics(K, outDir);
end


%% ========================================================================
function S = read_adni_sources(P)
src = P.SRC;
% ADNIMERGE
M = read_source(src, P.ADNI.merge, 'ADNI');
need = {'RID', 'M', 'EXAMDATE', 'DX', 'DX_bl', 'AGE', 'PTGENDER', 'APOE4', 'PTEDUCAT', 'CDRSB_bl'};
check_cols(M, need, 'ADNIMERGE');
M.RID = double(M.RID);  M.M = double(M.M);
M.DX = categorical(string(M.DX));  M.DX_bl = categorical(string(M.DX_bl));
if ~isdatetime(M.EXAMDATE), M.EXAMDATE = datetime(string(M.EXAMDATE)); end
for c = {'AGE', 'APOE4', 'PTEDUCAT', 'CDRSB_bl'}
    M.(c{1}) = to_num(M.(c{1}));
end
S.MERGE = sortrows(M, {'RID', 'M'});

% UW composite scores (not deduplicated, as in the original scripts)
U = read_source(src, P.ADNI.uw);
uwc = {'ADNI_MEM', 'ADNI_EF', 'ADNI_EF2', 'ADNI_LAN', 'ADNI_VS'};
check_cols(U, [{'RID', P.ADNI.uwVisitCol}, uwc], 'UW neuropsychological scores');
W = table(double(U.RID), convertVISCODE_v1(U.(P.ADNI.uwVisitCol)), 'VariableNames', {'RID', 'M'});
for c = uwc, W.(c{1}) = to_num(U.(c{1})); end
S.UW = sortrows(W, {'RID', 'M'});

% Amyloid PET
S.PETb = read_pet(src, P.ADNI.petBaseline, P);
S.PETk = read_pet(src, P.ADNI.petKinematics, P);
Pc = read_pet(src, P.ADNI.petCentiloids, P);
Pc = sortrows(Pc(~isnan(Pc.CENTILOIDS), :), {'RID', 'M'});
[~, i1] = unique(Pc.RID, 'first');
S.CLbl = table(Pc.RID(i1), Pc.CENTILOIDS(i1), 'VariableNames', {'RID', 'CL_bl'});

% WMH (UC Davis)
H = read_source(src, P.ADNI.wmh);
check_cols(H, {'RID', 'VISCODE', 'EXAMDATE', 'TOTAL_WMH'}, 'UC Davis WMH');
H.RID = double(H.RID);  H.TOTAL_WMH = to_num(H.TOTAL_WMH);
if ~isdatetime(H.EXAMDATE), H.EXAMDATE = datetime(string(H.EXAMDATE)); end
S.WMHraw = H;
H = sortrows(H, {'RID', 'EXAMDATE'});
H.M = convertVISCODE_v1(H.VISCODE);
H = H(~isnan(H.M), :);
H = sortrows(H, {'RID', 'M'});
H = deleteDuplicates_VISCODE(H, false);           % adni_aux, unchanged
S.WMH = H(:, {'RID', 'M', 'TOTAL_WMH'});
end


function T = read_pet(src, file, P)
% Amyloid PET as (RID, M, AMYLOID_STATUS, CENTILOIDS). The .mat of the
% original scripts already has M (variable tbl_PET). The UC Berkeley CSV
% of LONI gets M from P.ADNI.petVisitCol, and repeated (RID, M) are
% resolved by keeping the first scan.
[~, ~, ext] = fileparts(char(file));
if strcmpi(ext, '.mat')
    R = read_source(src, file, 'tbl_PET');
else
    R = read_source(src, file);
    if ~isempty(P.ADNI.petQC) && ismember(P.ADNI.petQC, R.Properties.VariableNames)
        R = R(to_num(R.(P.ADNI.petQC)) > 0, :);
    end
    R.M = convertVISCODE_v1(R.(P.ADNI.petVisitCol));
end
check_cols(R, {'RID', 'M', 'AMYLOID_STATUS'}, 'amyloid PET');
T = table(double(R.RID), double(R.M), to_num(R.AMYLOID_STATUS), 'VariableNames', {'RID', 'M', 'AMYLOID_STATUS'});
if ismember('CENTILOIDS', R.Properties.VariableNames)
    T.CENTILOIDS = to_num(R.CENTILOIDS);
else
    T.CENTILOIDS = nan(height(T), 1);
end
T = T(~isnan(T.M), :);
if ~strcmpi(ext, '.mat')
    [~, iu] = unique(T(:, {'RID', 'M'}), 'rows', 'stable');
    if numel(iu) < height(T)
        fprintf('[ADNI] PET: %d repeated (RID, M) rows removed\n', height(T) - numel(iu));
    end
    T = T(iu, :);
end
T = sortrows(T, {'RID', 'M'});
end


function V = conversion_table(M)
% getDataADNIMERGE_v1_3b without the feature matrices (which do not
% remove rows): CU, MCI, AD and SMC blocks, in this order.
F = {@convertTime_NC_v1_1, @convertTime_MCI_v1_2, @convertTime_AD_v1_1, @convertTime_SMC_v1_1};
ST = [0 1 2 -1];
V = table();
for k = 1:4
    [mask, cv, ct, on] = F{k}(M);
    T = M(mask, :);
    T.Convert = double(cv);  T.ConvertTime = ct;  T.onset = on;
    T.stMCI = repmat(ST(k), height(T), 1);
    V = [V; T]; %#ok<AGROW>
end
end


function rid = follow_up_long(V)
% bLong of prepare_ADNI_Amyloid: -onset/12 at the first row of each
% participant must be > 0, i.e. follow-up time > 0.
[~, i1] = unique(V.RID, 'first');      % V is sorted by (RID, M) within each block
rid = V.RID(i1(-V.onset(i1) / 12 > 0));
end


function A = join_markers(V, UW, PET, WMH)
A = sortrows(V, {'RID', 'M'});
A = outerjoin(drop_clash(A, UW), UW, 'Keys', {'RID', 'M'}, 'MergeKeys', true, 'Type', 'left');
A = outerjoin(drop_clash(A, PET), PET, 'Keys', {'RID', 'M'}, 'MergeKeys', true, 'Type', 'left');
A.AMYLOID_STATUS_bl = first_valid_by_subject(A.RID, A.M, A.AMYLOID_STATUS);
A = outerjoin(drop_clash(A, WMH), WMH, 'Keys', {'RID', 'M'}, 'MergeKeys', true, 'Type', 'left');
A.WMH_bl = first_valid_by_subject(A.RID, A.M, A.TOTAL_WMH);
A = sortrows(A, {'RID', 'M'});
end


function write_density(L, S, outDir)
% get_synthetic_baseline_cohort (CU, MCI) and build_ADNI_dementia.
% Amyloid: A status at the synthetic baseline, Centiloids = first PET with
% Centiloids. WMH: WMH_bl, V+ = WMH_bl >= 10 ml (rule of the converter).
B = L(L.M == 0, :);
[~, iu] = unique(B.RID, 'stable');  B = B(iu, :);
grp = ["CU", "MCI", "Dementia"];

% Dementia: ADNIMERGE, DX_bl == AD, >= 2 visits, M == 0
M = S.MERGE;
[cnt, ids] = groupcounts(M.RID);
D = M(ismember(M.RID, ids(cnt >= 2)) & M.M == 0 & string(M.DX_bl) == "AD", {'RID'});
[~, iu] = unique(D.RID, 'stable');  D = D(iu, :);
D.CL_bl = lookup(D.RID, S.CLbl.RID, S.CLbl.CL_bl);
H = S.WMHraw;
H.M = convertVISCODE_v1(H.VISCODE);
H = sortrows(H(~isnan(H.M) & ~isnan(H.TOTAL_WMH), {'RID', 'M', 'TOTAL_WMH'}), {'RID', 'M'});
[~, i1] = unique(H.RID, 'first');
D.WMH_bl = lookup(D.RID, H.RID(i1), H.TOTAL_WMH(i1));

A = table();  W = table();
for g = 1:3
    if g <= 2
        T = B(B.ExportGroup == g, :);
        st = T.AMYLOID_STATUS_bl;  cl = T.CENTILOIDS_bl;  wmh = T.WMH_bl;  id = T.RID;
    else
        cl = D.CL_bl;  st = double(cl > 20);  st(isnan(cl)) = NaN;  wmh = D.WMH_bl;  id = D.RID;
    end
    ma = st == 0 | st == 1;
    A = [A; table(id(ma), repmat(grp(g), sum(ma), 1), cl(ma), st(ma), ...
        'VariableNames', {'ID', 'GROUP', 'CENTILOIDS', 'A_STATUS'})]; %#ok<AGROW>
    mw = ~isnan(wmh);
    W = [W; table(id(mw), repmat(grp(g), sum(mw), 1), wmh(mw), double(wmh(mw) >= 10), ...
        'VariableNames', {'ID', 'GROUP', 'WMH_ML', 'V_STATUS'})]; %#ok<AGROW>
end
write(A, fullfile(outDir, 'ADNI_density_amyloid.csv'));
write(W, fullfile(outDir, 'ADNI_density_wmh.csv'));
fprintf('[ADNI] density amyloid N = %s (paper 607/647/191)\n', count_groups(A.GROUP, grp));
fprintf('[ADNI] density WMH     N = %s (paper 580/583/193)\n', count_groups(W.GROUP, grp));
end


function write_kinematics(K, outDir)
% export_ADNI_csv of the methodological repository, with the group masks
% of prepare/aux_DPM/prepare_ADNI_Amyloid (methodological repository).
TR = {'CU2MCI', 'MCI2Dem'};
SV = {[0 0; 1 0; 0 1], [0 1; 1 1; 0 2]};          % (Convert, stMCI) of ClinGroup 1..3
dx = string(K.DX_bl);
mask = {dx == "CN" | dx == "SMC" | ((dx == "EMCI" | dx == "LMCI") & K.Convert == 0), ...
        dx == "EMCI" | dx == "LMCI" | dx == "AD"};
for g = 1:2
    A = K(mask{g}, :);
    ClinGroup = nan(height(A), 1);
    for k = 1:3
        ClinGroup(A.Convert == SV{g}(k, 1) & A.stMCI == SV{g}(k, 2)) = k;
    end
    onset = nan(height(A), 1);
    m = ClinGroup == 2;
    onset(m) = A.AGE(m) + A.ConvertTime(m) / 12;
    A_bl = double(A.AMYLOID_STATUS_bl > 0);
    A_bl(isnan(A.AMYLOID_STATUS_bl)) = NaN;
    T = table(A.RID, A.AGE + A.M / 12, ClinGroup, A.ADNI_MEM, A.ADNI_EF, ...
              A.CENTILOIDS, A.TOTAL_WMH, A_bl, A.CENTILOIDS_bl, A.WMH_bl, onset, ...
              'VariableNames', {'ID', 'AGE_visit', 'ClinGroup', 'MEM', 'EF', ...
              'CENTILOIDS', 'WMH', 'A_bl', 'CENTILOIDS_bl', 'WMH_bl', 'onset_age_clin'});
    write(T, fullfile(outDir, sprintf('ADNI_%s.csv', TR{g})));
    fprintf('[ADNI] %s: ClinGroup 1/2/3 = %d/%d/%d participants\n', TR{g}, ...
        numel(unique(T.ID(T.ClinGroup == 1))), numel(unique(T.ID(T.ClinGroup == 2))), ...
        numel(unique(T.ID(T.ClinGroup == 3))));
end
end


function report_baseline(L)
for g = 1:2
    B = L(L.ExportGroup == g & L.M == 0, :);
    vA = B.AMYLOID_STATUS_bl == 0 | B.AMYLOID_STATUS_bl == 1;  vV = ~isnan(B.WMH_bl);
    gn = {'CU', 'MCI'};
    fprintf('[ADNI] %s: TOTAL %d | PET %d | WMH %d | PET+WMH %d\n', ...
        gn{g}, height(B), sum(vA), sum(vV), sum(vA & vV));
end
fprintf('       paper: CU 734 | 607 | 580 | 564   MCI 921 | 647 | 583 | 569\n');
end


%% ---- small helpers -----------------------------------------------------
function A = drop_clash(A, R)
% Recent ADNIMERGE releases also carry some of the joined columns (e.g.
% ADNI_MEM). The values of the source table are used, as in the original
% scripts, so the ADNIMERGE copies are removed before the join.
c = intersect(A.Properties.VariableNames, setdiff(R.Properties.VariableNames, {'RID', 'M'}));
if ~isempty(c)
    fprintf('[ADNI] ADNIMERGE columns replaced by the joined table: %s\n', strjoin(c, ', '));
    A = removevars(A, c);
end
end

function y = lookup(idT, idS, xS)
y = nan(numel(idT), 1);
[tf, loc] = ismember(idT, idS);
y(tf) = xS(loc(tf));
end

function x = to_num(x)
if isnumeric(x) || islogical(x), x = double(x); return; end
x = str2double(string(x));
end

function check_cols(T, need, what)
miss = setdiff(need, T.Properties.VariableNames);
if ~isempty(miss)
    error('adni_prepare:columns', '%s: missing column(s) %s', what, strjoin(miss, ', '));
end
end

function write(T, f)
writetable(T, f);
fprintf('[write] %s (%d rows)\n', f, height(T));
end

function s = count_groups(G, grp)
s = strjoin(arrayfun(@(g) sprintf('%d', sum(G == g)), grp, 'UniformOutput', false), '/');
end
