function ok = check_prepared_data(dataDir)
%CHECK_PREPARED_DATA  Check the tables of data/ before running the experiments.
%
%   ok = check_prepared_data()          data/ of the repository
%   ok = check_prepared_data(dataDir)
%
%   For every table it checks that the file exists and has the columns
%   the experiments read, and it prints the sample sizes next to those of
%   the paper. Experiments 3-4 also need the kinematic visit tables and
%   the transition ages of the DPM (data/tau/); for these it prints the
%   participants of each clinical group and checks that every
%   participant of the visit table has a transition age. Differences in the sample sizes mean that the selection of
%   participants differs from the published one: the experiments will run,
%   but their numbers will not match the paper.
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

root = fileparts(fileparts(mfilename('fullpath')));
if nargin < 1 || isempty(dataDir), dataDir = fullfile(root, 'data'); end
tauDir = fullfile(dataDir, 'tau');     % transition ages of the DPM
ok = true;

spec = { ...
 'ADNI_PET_amyloid_long.csv', {'RID','M','DX_bl','AGE','PTGENDER','APOE4','PTEDUCAT','CDRSB_bl', ...
     'ADNI_MEM','ADNI_EF','ADNI_EF2','ADNI_LAN','ADNI_VS','AMYLOID_STATUS','AMYLOID_STATUS_bl', ...
     'CENTILOIDS_bl','TOTAL_WMH','WMH_bl','Convert','ConvertTime','onset','ExportGroup'}; ...
 'ADNI_PET_amyloid.csv',      {'RID','M','onset','Convert','AMYLOID_STATUS_bl','WMH_bl','ExportGroup'}; ...
 'ADNI_WMH_long.csv',         {'RID','M','TOTAL_WMH','WMH_bl','ExportGroup'}; ...
 'NACC_amyloid_WMH.csv',      {'NACCID','NACCVNUM','FORMVER','NACCAGE','NACCUDSD_bl','CensureTime', ...
     'SEX','NACCNE4S','EDUC','CDRSUM','PHC_MEM','PHC_EXF','PHC_LAN','AMYLPET','AMYLPET_bl', ...
     'CENTILOIDS_bl','PHC_WMHVOL_Harmonized','WMH_bl','CONVERT','ConvertTime'}; ...
 'ADNI_density_amyloid.csv',  {'ID','GROUP','CENTILOIDS','A_STATUS'}; ...
 'ADNI_density_wmh.csv',      {'ID','GROUP','WMH_ML','V_STATUS'}; ...
 'NACC_density_amyloid.csv',  {'ID','GROUP','CENTILOIDS','A_STATUS'}; ...
 'NACC_density_wmh.csv',      {'ID','GROUP','WMH_ML','V_STATUS'}};
fprintf('\n=== Tables of %s ===\n', dataDir);
T = struct();
for k = 1:size(spec, 1)
    f = fullfile(dataDir, spec{k, 1});
    if ~exist(f, 'file')
        fprintf(2, '  MISSING  %s\n', spec{k, 1});  ok = false;  continue
    end
    X = readtable(f, 'TextType', 'string');
    miss = setdiff(spec{k, 2}, X.Properties.VariableNames);
    if isempty(miss)
        fprintf('  ok       %-28s %7d rows\n', spec{k, 1}, height(X));
    else
        fprintf(2, '  COLUMNS  %-28s missing %s\n', spec{k, 1}, strjoin(miss, ', '));  ok = false;
    end
    T.(matlab.lang.makeValidName(erase(spec{k, 1}, '.csv'))) = X;
end
fprintf('\n=== Experiments 3-4: kinematic visit tables and transition ages ===\n');
kin = {'ID','AGE_visit','ClinGroup','MEM','EF','CENTILOIDS','WMH','A_bl','CENTILOIDS_bl','WMH_bl','onset_age_clin'};
for co = {'ADNI', 'NACC'}
    for tr = {'CU2MCI', 'MCI2Dem'}
        fv = fullfile(dataDir, sprintf('%s_%s.csv', co{1}, tr{1}));
        ft = fullfile(tauDir, sprintf('tau_%s_%s.csv', co{1}, tr{1}));
        if ~exist(fv, 'file'), fprintf(2, '  MISSING  %s\n', fv);  ok = false; end
        if ~exist(ft, 'file'), fprintf(2, '  MISSING  %s\n', ft);  ok = false; end
        if ~exist(fv, 'file') || ~exist(ft, 'file'), continue; end
        V = readtable(fv);  A = readtable(ft);
        miss = setdiff(kin, V.Properties.VariableNames);
        if ~isempty(miss)
            fprintf(2, '  COLUMNS  %s missing %s\n', fv, strjoin(miss, ', '));  ok = false;  continue
        end
        ids = unique(V.ID(~isnan(V.ClinGroup)));
        noAge = setdiff(ids, A.ID);
        fprintf('  ok       %s_%s: ClinGroup 1/2/3 = %d/%d/%d participants; %d with transition age', ...
            co{1}, tr{1}, numel(unique(V.ID(V.ClinGroup == 1))), numel(unique(V.ID(V.ClinGroup == 2))), ...
            numel(unique(V.ID(V.ClinGroup == 3))), numel(intersect(ids, A.ID)));
        if isempty(noAge), fprintf('\n');
        else, fprintf(' (%d without it: left out by load_cohort)\n', numel(noAge)); end
    end
end

fprintf('\n=== Sample sizes (prepared / paper) ===\n');
if isfield(T, 'ADNI_PET_amyloid_long')
    A = T.ADNI_PET_amyloid_long;
    ref = [734 607 580 564; 921 647 583 569];
    for g = 1:2
        B = A(A.ExportGroup == g & A.M == 0, :);
        print_counts(sprintf('ADNI %s', gname(g)), counts(B.AMYLOID_STATUS_bl, B.WMH_bl), ref(g, :));
    end
end
if isfield(T, 'NACC_amyloid_WMH')
    N = T.NACC_amyloid_WMH;
    ref = [5751 1217 836 311; 3059 1152 442 198];  code = [1 3];
    for g = 1:2
        B = N(N.CensureTime > 0 & N.FORMVER == 3 & N.NACCAGE >= 60 & N.NACCUDSD_bl == code(g) & N.NACCVNUM == 1, :);
        print_counts(sprintf('NACC %s', gname(g)), counts(B.AMYLPET_bl, B.WMH_bl), ref(g, :));
    end
end
dref = struct('ADNI_density_amyloid', [607 647 191], 'ADNI_density_wmh', [580 583 193], ...
              'NACC_density_amyloid', [629 222 284], 'NACC_density_wmh', [836 442 180]);
for f = fieldnames(dref)'
    if ~isfield(T, f{1}), continue; end
    G = T.(f{1}).GROUP;
    n = [sum(G == "CU"), sum(G == "MCI"), sum(G == "Dementia")];
    fprintf('  %-22s CU/MCI/Dem %s / %s %s\n', f{1}, mat2str(n), mat2str(dref.(f{1})), flag(n, dref.(f{1})));
end
fprintf('  (TOTAL, PET, WMH, PET+WMH: Table 2. Densities: Figs. 4-5.)\n\n');
end


function n = counts(a, w)
vA = a == 0 | a == 1;  vV = ~isnan(w);
n = [numel(a), sum(vA), sum(vV), sum(vA & vV)];
end

function print_counts(lab, n, ref)
fprintf('  %-22s TOTAL/PET/WMH/PET+WMH %s / %s %s\n', lab, mat2str(n), mat2str(ref), flag(n, ref));
end

function s = flag(n, ref)
if isequal(n, ref), s = 'OK'; else, s = '<-- differs'; end
end

function s = gname(g)
c = {'CU', 'MCI'};  s = c{g};
end
