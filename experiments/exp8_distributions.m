function exp8_distributions(mode)
%EXP8_DISTRIBUTIONS  Centiloid and WMH distributions, ADNI vs NACC.
%
%   exp8_distributions('real')
%
%   Kernel density estimates (ksdensity, Silverman bandwidth) of Centiloids
%   and of log(WMH) in CU, MCI and dementia, by cohort, and the similarity
%   between cohorts in each group: overlapping coefficient (OVL) with a
%   percentile bootstrap 95 % CI, Wasserstein distance, Kolmogorov-Smirnov
%   D, and a permutation test on the OVL (C.N_BOOT_DENS, C.N_PERM_DENS;
%   fixed seed).
%
%   Paper items (check against the final PDF)
%     Fig. 4   fig_density_amyloid_ADNI_vs_NACC.png
%     Fig. 5   fig_density_wmh_ADNI_vs_NACC.png
%     Table 6  amyloid_density_similarity_ADNI_vs_NACC.csv,
%              wmh_density_similarity_ADNI_vs_NACC.csv
%   Outputs: results/<mode>/exp8_distributions/
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

if nargin < 1, mode = 'real'; end
C = config(mode);
out = fullfile(C.resultsDir, 'exp8_distributions');
if ~exist(out, 'dir'), mkdir(out); end
diary(fullfile(out, 'log.txt'));  cleanup = onCleanup(@() diary('off'));
plot_amyloid_density_ADNI_vs_NACC(C.dataDir, out, C.N_BOOT_DENS, C.N_PERM_DENS, C.CHECK_N);
plot_WMH_density_ADNI_vs_NACC(C.dataDir, out, C.N_BOOT_DENS, C.N_PERM_DENS, C.CHECK_N);
end
