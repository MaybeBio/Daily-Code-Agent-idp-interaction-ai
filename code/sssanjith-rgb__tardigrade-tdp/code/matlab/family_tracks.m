% family_tracks.m
% Family-level summary of the TDP ranking, from the rankings CSV.
% The composite is disorder-driven, so families sit apart: LEAM and
% CAHS on top, SAHS at the bottom. That does NOT mean SAHS do not
% protect. SAHS protect extracellular structures by a more ordered
% mechanism, and Dsup protects DNA, so each family needs its own
% track in future work. This script prints the family means and the
% within-family order.
% Run from tardigrade-tdp/matlab, after tardigrade_pipeline.
% Usage: family_tracks

R = readtable('../tardigrade_tdp_rankings.csv','TextType','string');
fams = unique(R.family);
fprintf('Family tracks, composite score:\n');
for k = 1:numel(fams)
    m = strcmp(R.family, fams(k));
    fprintf('  %s n=%d mean=%.3f range %.3f to %.3f\n', fams(k), sum(m), ...
        mean(R.composite_score(m)), min(R.composite_score(m)), max(R.composite_score(m)));
    fprintf('    within-family order: %s\n', strjoin(cellstr(R.accession(m)), ', '));
end
% Disorder vs pLDDT, the two independent disorder measures.
% Pearson and Spearman by hand, no toolbox, so no corr() call.
a = R.disorder_frac; b = R.plddt_mean;
ac = a - mean(a); bc = b - mean(b);
pear = sum(ac.*bc) / sqrt(sum(ac.^2)*sum(bc.^2));
[~, ia] = sort(a); ra = zeros(size(a)); ra(ia) = 1:numel(a);
[~, ib] = sort(b); rb = zeros(size(b)); rb(ib) = 1:numel(b);
ra = ra - mean(ra); rb = rb - mean(rb);
rho = sum(ra.*rb) / sqrt(sum(ra.^2)*sum(rb.^2));
fprintf('Disorder fraction vs mean pLDDT: Pearson %.3f, Spearman %.3f\n', ...
    pear, rho);
fprintf('Negative means the two disorder measures agree.\n');
