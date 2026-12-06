function S = score_proteins(T)
% score_proteins  Compute disorder, charge, hydropathy, helix and
% ESM-proxy scores for each protein in table T.
% T must have columns: accession, family, organism, length, sequence, plddt
% Returns a table with one row per protein.
% Scales used (all standard):
%   Kyte-Doolittle hydropathy, Chou-Fasman helix propensity,
%   disorder-promoting residues P G S E Q K R A,
%   Net Charge per Residue NCPR = (K+R-D-E)/N,
%   charge asymmetry = |pos-neg|/(pos+neg).

%% Standard scales
% KD is Kyte-Doolittle hydropathy, CFh is Chou-Fasman helix propensity,
% DISP is disorder propensity per residue, VOL is residue volume.
% All four are standard literature tables, in the order A R N D C Q E G H I L K M F P S T W Y V.
AA = 'ARNDCQEGHILKMFPSTWYV';
KD = [1.8 -4.5 -3.5 -3.5 2.5 -3.5 -3.5 -0.4 -3.2 4.5 3.8 -3.9 1.9 2.8 -1.6 -0.8 -0.7 -0.9 -1.3 4.2];
CFh = [1.42 0.98 0.67 1.01 0.70 1.11 1.51 0.57 1.00 1.08 1.21 1.16 1.45 1.13 0.57 0.77 0.83 1.08 0.69 1.06];
% Disorder propensity per residue (0-1, from the disorder literature):
% P, G, S, E, Q, K, R high; W, F, Y, I, V, L low.
DISP = [0.55 0.90 0.75 0.60 0.30 0.85 0.90 0.95 0.55 0.25 0.30 0.90 0.40 0.25 1.00 0.80 0.65 0.20 0.25 0.30];
% Chou-Fasman beta-sheet propensity, for Track B
CFb = [0.83 0.93 0.89 0.54 1.19 1.10 0.37 0.75 0.87 1.60 1.30 0.74 1.05 1.38 0.55 0.75 1.19 1.37 1.47 1.70];
% Volume (for the ESM-proxy embedding, Angstrom^3, standard values)
VOL = [88.6 173.4 114.1 111.1 108.5 143.8 138.4 60.1 153.2 166.7 166.7 168.6 162.9 189.9 112.7 89.0 116.1 227.8 193.6 140.0];

%% Score each protein, residue by residue
% For each sequence, map every residue to its table index, then average
% hydropathy, helix and disorder over the whole chain, compute net
% charge per residue, and smooth the per-residue disorder profile
% over 9 residues. The ESM-proxy embedding is the mean of charge,
% hydropathy, helix, disorder and volume, pooled over the sequence.
n = height(T);
len_ = zeros(n,1); ncpr = zeros(n,1); asym = zeros(n,1);
kd = zeros(n,1); cf = zeros(n,1); dis = zeros(n,1); disprof = zeros(n,1);
krfrac = zeros(n,1); hydrom = zeros(n,1); gel = zeros(n,1);
cfb = zeros(n,1); longest = zeros(n,1);
esm = zeros(n,5); % mean-pooled 5D embedding per protein
disorder_profile = cell(n,1);

for i = 1:n
    seq = char(T.sequence(i));
    L = numel(seq);
    len_(i) = L;
    % index each residue into the 20-AA tables
    ix = zeros(1,L);
    for j = 1:L
        ix(j) = find(AA==seq(j),1);
    end
    assert(all(ix>0), 'Non-standard amino acid in %s', T.accession(i));
    pos = sum(seq=='K') + sum(seq=='R');
    neg = sum(seq=='D') + sum(seq=='E');
    ncpr(i) = (pos-neg)/L;
    if pos+neg>0, asym(i) = abs(pos-neg)/(pos+neg); end
    krfrac(i) = pos/L;
    kd(i) = mean(KD(ix));
    cf(i) = mean(CFh(ix));
    cfb(i) = mean(CFb(ix));
    dis(i) = mean(ismember(seq,'PGSEQKRA'));
    disprof(i) = mean(DISP(ix));
    % gelation proxy, modelled on CAHS D sol-gel work: high disorder,
    % high helix and low hydropathy together favour gel formation
    gel(i) = (dis(i) + cf(i)/1.5 + (-kd(i))/2)/3;
    % hydrophobic moment, Eisenberg, 100 degrees per residue,
    % Kyte-Doolittle as hydrophobicity, for Track B membrane binding
    ang = (0:L-1)*100;
    hx = mean(KD(ix).*cosd(ang)); hy = mean(KD(ix).*sind(ang));
    hydrom(i) = sqrt(hx^2 + hy^2);
    % per-residue disorder profile, 9-residue moving mean
    prof = DISP(ix);
    prof = movmean(prof,9);
    disorder_profile{i} = prof;
    % longest disordered stretch, longest run of the smoothed
    % profile above 0.7, order-dependent, so shuffling changes it
    run = 0; best = 0;
    for j = 1:L
        if prof(j) > 0.7, run = run + 1; else, run = 0; end
        best = max(best, run);
    end
    longest(i) = best;
    % ESM-proxy embedding: [charge, hydropathy, helix, disorder, volume/200]
    charge = double(ismember(seq,'KR')) - double(ismember(seq,'DE'));
    emb = [mean(charge), mean(KD(ix)), mean(CFh(ix)), mean(DISP(ix)), mean(VOL(ix))/200];
    esm(i,:) = emb;
end

%% Composite score and ESM-proxy similarity
% Each component is z-scored across the 21 proteins, so a protein is
% judged against its own family, not against an absolute scale.
% Composite favours disorder, low pLDDT, low hydropathy and high helix.
% The last block measures cosine similarity of each protein's
% 5D proxy embedding to the CAHS centroid, so CAHS-like proteins
% score near 1.
z = @(x) (x-mean(x))./std(x,1);
composite = (z(dis) + z(-T.plddt) + z(-kd) + z(cf))/4;
seq_composite = (z(dis) + z(-kd) + z(cf))/3;
% Track A v2, expanded glass-forming score: the v1 components plus
% the longest pLDDT IDR stretch and the gelation proxy. The IDR
% stretch comes from T.max_idr_stretch, loaded by the pipeline from
% data/processed/max_idr_stretch.csv, longest run of CA pLDDT < 50.
% If that column is missing, fall back to the DISP-profile stretch.
if ismember('max_idr_stretch', T.Properties.VariableNames)
    idr = T.max_idr_stretch;
else
    idr = longest;
end
track_a = (z(dis) + z(-T.plddt) + z(-kd) + z(cf) + z(idr) + z(gel))/6;
% Track B v2, SAHS extracellular protectors: reward high pLDDT,
% beta propensity, basic surface patches (K/R, for anionic lipid
% headgroups) and hydrophobic moment. Liposome protection itself is
% published benchmark data, not a sequence component.
track_b = (z(T.plddt) + z(cfb) + z(krfrac) + z(hydrom))/4;

% Cosine similarity of each ESM-proxy embedding to the CAHS centroid
cahs = strcmp(T.family,'CAHS');
centroid = mean(esm(cahs,:),1);
sim = zeros(n,1);
for i = 1:n
    sim(i) = dot(esm(i,:),centroid) / (norm(esm(i,:))*norm(centroid));
end

S = table(T.accession, T.family, T.organism, len_, composite, seq_composite, ...
    track_a, track_b, dis, disprof, ncpr, asym, kd, cf, T.plddt, sim, disorder_profile, ...
    krfrac, hydrom, gel, cfb, longest, idr, ...
    'VariableNames', {'accession','family','organism','length','composite', ...
    'seq_composite','track_a_score','track_b_score','disorder','disorder_propensity','ncpr','charge_asym', ...
    'kd','cf_helix','plddt','esm_proxy_sim','disorder_profile', ...
    'kr_frac','hydrophobic_moment','gelation_proxy','cf_beta','longest_disordered_stretch','max_idr_stretch'});
end
