function p = bootstrap_null(T, S, nNull)
% bootstrap_null  Empirical p-values against shuffled null sequences.
% For each protein, shuffle its own sequence nNull times. A shuffle
% preserves the exact amino acid composition and destroys only the
% local order and charge/hydrophobic patterning.
%
% The score must include an order-dependent component. Composition
% means (disorder fraction, KD, CF) are all invariant under
% shuffling, so a score built from them alone cannot change under
% shuffling and every p comes out 1.0. The score here adds the
% longest disordered stretch, which is order-dependent, so
% shuffling genuinely changes the score. The three composition
% components are invariant, so only the stretch is recomputed per
% null, which keeps the run fast. p = (count(null >= observed)+1)
% / (nNull+1). pLDDT is NOT used here, a shuffled sequence has no
% AlphaFold model. rng(7) is fixed in the pipeline.

AA = 'ARNDCQEGHILKMFPSTWYV';
DISP = [0.55 0.90 0.75 0.60 0.30 0.85 0.90 0.95 0.55 0.25 0.30 0.90 0.40 0.25 1.00 0.80 0.65 0.20 0.25 0.30];

%% Reference means and SDs, from the real proteins
% The observed 4-component score for each protein uses these refs,
% and each shuffled null is scored against the same refs.
m_dis = mean(S.disorder); sd_dis = std(S.disorder,1);
m_kd = mean(-S.kd); sd_kd = std(-S.kd,1);
m_cf = mean(S.cf_helix); sd_cf = std(S.cf_helix,1);
m_st = mean(S.longest_disordered_stretch); sd_st = std(S.longest_disordered_stretch,1);

%% Shuffle each sequence and score only the stretch
% Disorder, KD and CF means do not change under shuffling, so their
% z components are fixed per protein. Only the longest run of the
% smoothed DISP profile above 0.7 changes, and that is what the
% null distribution tests.
n = height(T);
p = zeros(n,1);
for i = 1:n
    seq = char(T.sequence(i));
    L = numel(seq);
    ix0 = zeros(1,L);
    for j = 1:L, ix0(j) = find(AA==seq(j),1); end
    base3 = ((S.disorder(i)-m_dis)/sd_dis + (-S.kd(i)-m_kd)/sd_kd ...
        + (S.cf_helix(i)-m_cf)/sd_cf);
    obs = (base3 + (S.longest_disordered_stretch(i)-m_st)/sd_st)/4;
    cnt = 0;
    for k = 1:nNull
        ix = ix0(randperm(L));
        prof = movmean(DISP(ix),9);
        % longest run above 0.7, vectorised with diff, no residue loop
        d = diff([0, prof > 0.7, 0]);
        starts = find(d == 1); ends = find(d == -1);
        best = max(ends - starts);
        nullscore = (base3 + (best-m_st)/sd_st)/4;
        if nullscore >= obs, cnt = cnt + 1; end
    end
    p(i) = (cnt+1)/(nNull+1);
    fprintf('  %s p=%.4f\n', T.accession(i), p(i));
end
end
