% run_prepare.m
% Builds every table of data/ from the ADNI and NACC source files and from
% the outputs of the disease progression models (DPM).
% Edit prepare/prepare_config.m first, then run this script from the root
% of the repository (or from prepare/).
%
%   ADNI   baseline, density and kinematic tables, from the LONI CSV files
%          or from the .mat/.xlsx of the original scripts
%   NACC   baseline and density tables, from the derived tables of the
%          original scripts ('author') or from the investigator files
%          ('raw')
%   DPM    transition ages of ADNI and NACC (CU -> MCI, MCI -> dementia)
%          in data/tau/, and NACC kinematic tables
%
% None of the files written here may be uploaded to GitHub: data/*.csv
% and data/tau/*.csv are in .gitignore (ADNI and NACC Data Use
% Agreements). Finally, check_prepared_data checks every table and
% compares the sample sizes with those of the paper.
%
% Authorship: Carlos Platero (UPM), with the collaboration of Claude
% (Anthropic).

here_ = fileparts(mfilename('fullpath'));
root_ = fileparts(here_);
addpath(root_, here_, fullfile(here_, 'adni_aux'));
P = prepare_config();
if ~is_abs_(P.SRC), P.SRC = fullfile(here_, P.SRC); end
outDir_ = P.OUT;  if isempty(outDir_), outDir_ = fullfile(root_, 'data'); end

adni_prepare(P, outDir_);      % experiments 1-8 (ADNI)
nacc_prepare(P, outDir_);      % experiments 1-2 and 5-8 (NACC)
dpm_prepare(P, outDir_);       % experiments 3-4: transition ages, NACC kinematics

check_prepared_data(outDir_);
clear here_ root_ outDir_

function tf = is_abs_(p)
p = char(p);
tf = ~isempty(p) && (p(1) == '/' || p(1) == '\' || (numel(p) > 1 && p(2) == ':'));
end
