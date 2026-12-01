function exp6_regression(mode)
%EXP6_REGRESSION  Linear models with an amyloid x vascular term.
%
%   exp6_regression('real')
%
%   Cognition ~ 1 + Age + Education + CL + log(WMH) + CL x log(WMH), one
%   model per cohort, baseline group and domain (EF, MEM), standardized
%   predictors, Holm correction of the eight interaction terms and minimum
%   detectable effect (see src/regression/regression_AxV.m).
%
%   Paper items (check against the final PDF)
%     Tables S13-S16  tableS13_reg_ADNI_CU.tex ... tableS16_reg_NACC_MCI.tex
%     Holm and MDE    regression_AxV_terms.csv (Section 4.3, Section S5.4)
%   Outputs: results/<mode>/exp6_regression/
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

if nargin < 1, mode = 'real'; end
C = config(mode);
out = fullfile(C.resultsDir, 'exp6_regression');
if ~exist(out, 'dir'), mkdir(out); end
diary(fullfile(out, 'log.txt'));  cleanup = onCleanup(@() diary('off'));
regression_AxV(C.dataDir, out, C.CHECK_N);
end
