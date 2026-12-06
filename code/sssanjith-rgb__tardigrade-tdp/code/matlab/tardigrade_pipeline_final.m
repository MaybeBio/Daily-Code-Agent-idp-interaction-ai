% tardigrade_pipeline_final.m, final-set workflow.
% Rank tardigrade disordered proteins (TDPs) by vitrification potential.
% Data: 40 proteins, 21 curated UniProt proteins (CAHS, SAHS, MAHS, LEAM,
% Dsup) plus 18 UniProt BLAST homologs of CAHS D (P0CU43) plus P0CU48
% (CAHS6, the one new scorable protein from the NCBI BLAST set, a deleted
% UniProt entry whose AlphaFold model still exists), all with an AlphaFold
% model. Sources are in ../data/final_proteins.csv, final_plddt.csv,
% and data/processed/final_max_idr_stretch.csv and final_iupred3_means.csv.
% The 12 weak UniProt BLAST hits are excluded, listed in
% data/processed/excluded_homologs.csv with reasons. The 119 NCBI homologs
% that could not be scored are listed in
% data/processed/ncbi_excluded_homologs.csv with reasons, mostly no UniProt
% entry and therefore no AlphaFold model. Five homologs annotated
% uncharacterized in UniProt are classified CAHS here by homology to CAHS D.
% Four CAHS proteins have no IUPred3 mean, the IUPred3 server holds
% a stale UniProt snapshot for them, so they are left as NaN.
% Only 3 of the 10 tardigrade species have a genome assembly
% in NCBI. The other 7 have transcriptome assemblies only.
% See species_assemblies.csv. The pipeline uses protein sequences,
% so this does not change the ranking.
%
% Track A composite (intracellular glass-formers):
%   track_a = mean(z(disorder), z(-pLDDT), z(-KyteDoolittle),
%                  z(ChouFasman helix), z(max IDR stretch), z(gelation))
% The v1 composite, mean of the first four, is kept alongside for
% comparison. Track B (SAHS, extracellular) is scored separately on
% pLDDT, beta propensity, basic surface patches and hydrophobic
% moment, because SAHS protect liposomes and cells, not enzymes.
%
% ESM-2 style embedding: this code does NOT run ESM-2 weights.
% ESM-2 is Python/HuggingFace and needs a GPU. Here we use a
% 5-dimensional physicochemical embedding per residue
% (charge, hydropathy, helix propensity, disorder propensity, volume),
% mean-pooled per protein, and cosine similarity to the CAHS centroid.
% It is labelled "esm_proxy" everywhere, never "ESM-2".
%
% Bootstrap: 10000 shuffled null sequences per protein, each an exact
% shuffle of the protein's own sequence, so composition is preserved
% and only order is destroyed. The null score uses the longest
% disordered stretch, which is order-dependent, plus the three
% composition components. p is the fraction of nulls reaching the
% observed score. Benjamini-Hochberg FDR is applied across all 40.
% Run time in MATLAB Online is a few minutes. rng(7) is fixed.
%
% Usage: run tardigrade_pipeline_final in the matlab/ folder.
% Outputs: ../results/ranking_track_a_final.csv,
% ../figures_final/*.png, run_log_final.txt

clear; clc; rng(7);
t0 = tic;
logfid = fopen('../run_log_final.txt','w');
fprintf(logfid,'tardigrade_pipeline final run %s\n', datestr(now));
fprintf('Tardigrade TDP pipeline, final set, 40 proteins\n');

%% 1. Load curated data
% Read the 40 protein sequences and the AlphaFold mean pLDDT for each,
% join them by accession, and stop at once if any pLDDT is missing
% or the count is not 40, so a bad data file cannot silently change
% the ranking. Then join the longest IDR stretch and the IUPred3 mean.
T = readtable('../data/final_proteins.csv','TextType','string');
P = readtable('../data/final_plddt.csv','TextType','string');
[~, idx] = ismember(T.accession, P.accession);
T.plddt = P.plddt_mean(idx);
assert(all(~isnan(T.plddt)), 'Missing pLDDT for some accessions');
assert(height(T)==40, 'Expected 40 proteins (21 curated + 18 UniProt homologs + P0CU48)');
IDR = readtable('../data/processed/final_max_idr_stretch.csv','TextType','string');
[~, idx2] = ismember(T.accession, IDR.accession);
T.max_idr_stretch = IDR.max_idr_stretch(idx2);
assert(all(~isnan(T.max_idr_stretch)), 'Missing IDR stretch for some accessions');
IU = readtable('../data/processed/final_iupred3_means.csv','TextType','string');
[~, idx3] = ismember(T.accession, IU.accession);
T.iupred3_mean = NaN(height(T),1);
hit = idx3 > 0;
T.iupred3_mean(hit) = IU.iupred3_mean(idx3(hit));
fprintf('Loaded %d proteins, families: %s\n', height(T), strjoin(unique(T.family), ', '));
fprintf('IUPred3 means present for %d of 40 proteins\n', sum(hit));

%% 2. Score proteins, Track A and Track B
% score_proteins computes disorder, hydropathy, helix, charge and the
% ESM-proxy embedding for each protein, then the v1 composite, the
% Track A score and the Track B score.
S = score_proteins(T);
fprintf('Scored. Top 3 by Track A:\n');
[~, order] = sort(S.track_a_score,'descend');
for k = 1:3
    fprintf('  %d. %s %s track_a=%.3f composite_v1=%.3f\n', k, S.accession(order(k)), S.family(order(k)), S.track_a_score(order(k)), S.composite(order(k)));
end
fprintf('Top 3 by Track B (SAHS track):\n');
[~, orderb] = sort(S.track_b_score,'descend');
for k = 1:3
    fprintf('  %d. %s %s track_b=%.3f\n', k, S.accession(orderb(k)), S.family(orderb(k)), S.track_b_score(orderb(k)));
end

%% 3. Shuffled bootstrap, 10000 nulls per protein, plus BH FDR
% Each null is an exact shuffle of the protein's own sequence. The
% p-value is how often a shuffled sequence scores as high as the
% real protein. FDR q-values correct for testing 40 proteins at once.
fprintf('Shuffled bootstrap 10000 nulls per protein...\n');
S.p_shuffled = bootstrap_null(T, S, 10000);
S.q_fdr = bh_fdr(S.p_shuffled);
fprintf('Bootstrap done. p<0.05 for %d of 40 proteins, q<0.05 for %d.\n', sum(S.p_shuffled<0.05), sum(S.q_fdr<0.05));

%% 4. In silico mutagenesis, 5 percent Ala, 200 replicates
% If the ranking is real, swapping 5 percent of residues to Ala should
% barely move it, so the mean Spearman rho should stay near 1.
fprintf('Mutagenesis stability test, Track A...\n');
SpearmanMean = mutagenesis_test(T, S, 200);
fprintf('Mutagenesis mean Spearman rho = %.3f\n', SpearmanMean);

%% 5. LDH validation, family level
% Boothby 2017 showed CAHS preserves 100 percent of LDH activity
% after drying, against about 10 percent for trehalose and BSA and
% under 1 percent for LDH alone. This step only prints that table
% and the CAHS family mean, it does not fit a correlation.
L = readtable('../data/ldh_validation.csv','TextType','string');
fprintf('LDH validation (Boothby et al 2017 Fig 6C):\n');
disp(L);
cahsMean = mean(S.track_a_score(strcmp(S.family,'CAHS')));
fprintf('CAHS family mean Track A = %.3f\n', cahsMean);

%% 6. IUPred3 check
% Mean IUPred3 against disorder fraction, Pearson by hand, and flag
% proteins where the two disorder measures disagree most. Four CAHS
% proteins have no IUPred3 mean and are left out of this check.
m = ~isnan(T.iupred3_mean);
a = S.disorder(m); b = T.iupred3_mean(m);
ac = a - mean(a); bc = b - mean(b);
pear = sum(ac.*bc) / sqrt(sum(ac.^2)*sum(bc.^2));
fprintf('IUPred3 mean vs disorder fraction, n=%d, Pearson %.3f\n', sum(m), pear);
[~, flag] = max(abs(b - a));
accs = T.accession(m);
fprintf('Largest IUPred3 minus disorder gap: %s\n', accs(flag));

%% 7. Figures and rankings
% make_figures writes the PNGs, then the Track A rankings table is
% sorted descending, re-ranked 1 to 40, checked for finite scores
% and valid p-values, and written to CSV. That assert is the last
% guard against a silent bad run.
make_figures(T, S, '../figures_final');
out = table((1:height(S))', S.accession, S.family, S.organism, ...
    S.length, S.track_a_score, S.composite, S.seq_composite, ...
    S.track_b_score, S.p_shuffled, S.q_fdr, ...
    S.disorder, S.ncpr, S.kd, S.cf_helix, S.plddt, S.max_idr_stretch, ...
    S.gelation_proxy, S.longest_disordered_stretch, T.iupred3_mean, ...
    'VariableNames', {'rank','accession','family','organism','length', ...
    'track_a_score','composite_v1','seq_composite','track_b_score', ...
    'p_shuffled','q_fdr','disorder_frac','ncpr','kd_mean','cf_helix', ...
    'plddt_mean','max_idr_stretch','gelation_proxy','longest_disordered_stretch','iupred3_mean'});
[~, order] = sort(out.track_a_score,'descend');
out = out(order,:);
out.rank = (1:height(out))';
assert(all(isfinite(out.track_a_score)) && all(out.p_shuffled>0 & out.p_shuffled<=1), 'Bad scores in rankings table');
if ~exist('../results','dir'), mkdir('../results'); end
writetable(out, '../results/ranking_track_a_final.csv');
fprintf('Wrote ../results/ranking_track_a_final.csv, %d rows\n', height(out));
fprintf(logfid,'Top Track A: %s track_a=%.3f\n', out.accession{1}, out.track_a_score(1));
fprintf(logfid,'Mutagenesis mean Spearman rho=%.3f\n', SpearmanMean);
fprintf(logfid,'Elapsed %.1f min\n', toc(t0)/60);
fclose(logfid);
fprintf('Done in %.1f min. See results/ranking_track_a_final.csv and figures_final/\n', toc(t0)/60);
