function rhoMean = mutagenesis_test(T, S, nRep)
% mutagenesis_test  Rank stability under 5 percent alanine mutation.
% Each replicate mutates 5 percent of residues (at least 1) in every
% protein to Ala, recomputes the Track A score, and records the
% Spearman rank correlation with the original Track A ranking.
% Returns the mean Spearman rho across replicates.
% Spearman is computed by hand (no toolbox needed).
% The IDR stretch is recomputed from the mutant sequence, while
% pLDDT stays fixed per protein, since mutation does not change the
% AlphaFold model in this test.

%% Scales and reference means
% KD and CFh are the same Kyte-Doolittle and Chou-Fasman tables used in
% score_proteins, so a mutated sequence is scored on the same scale.
% The means and SDs below are from the real proteins, so the mutated
% scores are z-scored against the real distribution, not their own.
AA = 'ARNDCQEGHILKMFPSTWYV';
KD = [1.8 -4.5 -3.5 -3.5 2.5 -3.5 -3.5 -0.4 -3.2 4.5 3.8 -3.9 1.9 2.8 -1.6 -0.8 -0.7 -0.9 -1.3 4.2];
CFh = [1.42 0.98 0.67 1.01 0.70 1.11 1.51 0.57 1.00 1.08 1.21 1.16 1.45 1.13 0.57 0.77 0.83 1.08 0.69 1.06];
DISP = [0.55 0.90 0.75 0.60 0.30 0.85 0.90 0.95 0.55 0.25 0.30 0.90 0.40 0.25 1.00 0.80 0.65 0.20 0.25 0.30];
m_dis = mean(S.disorder); sd_dis = std(S.disorder,1);
m_pld = mean(-S.plddt); sd_pld = std(-S.plddt,1);
m_kd = mean(-S.kd); sd_kd = std(-S.kd,1);
m_cf = mean(S.cf_helix); sd_cf = std(S.cf_helix,1);
% The IDR component here uses the DISP-profile stretch, recomputed
% for each mutant, not the pLDDT stretch, which mutation cannot
% change. The base ranking below is built the same way, so base and
% mutant are scored by the same function.
m_idr = mean(S.longest_disordered_stretch); sd_idr = std(S.longest_disordered_stretch,1);
m_gel = mean(S.gelation_proxy); sd_gel = std(S.gelation_proxy,1);
%% Mutate 5 percent of residues to Ala and rescore
% Alanine is small and neutral, so swapping 5 percent of residues to Ala
% is a gentle perturbation. If the ranking survives it, the ranking is
% driven by the whole sequence, not by a few key residues.
% Base Track A, but with the DISP-profile stretch in place of the
% pLDDT stretch, so base and mutant use the same scoring function.
base = ((S.disorder-m_dis)/sd_dis + (-S.plddt-m_pld)/sd_pld ...
    + (-S.kd-m_kd)/sd_kd + (S.cf_helix-m_cf)/sd_cf ...
    + (S.longest_disordered_stretch-m_idr)/sd_idr + (S.gelation_proxy-m_gel)/sd_gel)/6;
n = height(T);
rhos = zeros(nRep,1);
for rep = 1:nRep
    newscore = zeros(n,1);
    for i = 1:n
        seq = char(T.sequence(i));
        L = numel(seq);
        nmut = max(1, round(0.05*L));
        pos = randperm(L, nmut);
        seq(pos) = 'A';
        ix = zeros(1,L);
        for j = 1:L, ix(j) = find(AA==seq(j),1); end
        dis = mean(ismember(seq,'PGSEQKRA'));
        kd = mean(KD(ix)); cf = mean(CFh(ix));
        gel = (dis + cf/1.5 + (-kd)/2)/3;
        prof = movmean(DISP(ix),9);
        d = diff([0, prof > 0.7, 0]);
        starts = find(d == 1); ends = find(d == -1);
        stretch = max(ends - starts);
        newscore(i) = ((dis-m_dis)/sd_dis + (-S.plddt(i)-m_pld)/sd_pld ...
            + (-kd-m_kd)/sd_kd + (cf-m_cf)/sd_cf ...
            + (stretch-m_idr)/sd_idr + (gel-m_gel)/sd_gel)/6;
    end
    rhos(rep) = spearman_rho(base, newscore);
end
rhoMean = mean(rhos);
fprintf('Mutagenesis: mean rho=%.3f, min rho=%.3f over %d replicates\n', rhoMean, min(rhos), nRep);
end
% Spearman rank correlation, by hand
% This must stay a plain % comment, not a %% section break. A %%
% break between the main function and this local function makes
% MATLAB read the file as a script, which errors because the local
% function name matches the script name.
% Spearman compares the order of the proteins, not the raw scores.
% Each score is replaced by its rank, the ranks are centred, and the
% Pearson correlation of the centred ranks is the Spearman rho.
% A rho near 1 means the mutated ranking is almost the same order.
function rho = spearman_rho(a,b)
[~, ia] = sort(a); ra = zeros(size(a)); ra(ia) = 1:numel(a);
[~, ib] = sort(b); rb = zeros(size(b)); rb(ib) = 1:numel(b);
ra = ra - mean(ra); rb = rb - mean(rb);
rho = sum(ra.*rb) / sqrt(sum(ra.^2)*sum(rb.^2));
end
