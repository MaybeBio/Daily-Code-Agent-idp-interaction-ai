% score_controls.m
% Score the calibration controls on the same scale as the 39 expanded-set proteins.
% Controls are in ../data/controls.csv: alpha-synuclein (disordered,
% did NOT protect LDH in Boothby 2017), ubiquitin (single unit),
% BSA (ordered, about 10 percent LDH protection), human LDH
% (the enzyme being protected, not a protector).
% The controls are z-scored with the TDP means and SDs, NOT with
% their own, so a control composite of 0 means average for a TDP,
% and a control can be placed in the TDP ranking.
% Run from tardigrade-tdp/matlab, after tardigrade_pipeline_expanded.
% Usage: score_controls_expanded
% Output: prints each control composite and its would-be rank in 40.

T = readtable('../data/expanded_proteins.csv','TextType','string');
P = readtable('../data/expanded_plddt.csv','TextType','string');
[~, idx] = ismember(T.accession, P.accession);
T.plddt = P.plddt_mean(idx);
S = score_proteins(T);

C = readtable('../data/controls.csv','TextType','string');
C.plddt = C.plddt_mean;
Sc = score_proteins(C);
% Sc.esm_proxy_sim is NaN here, there is no CAHS row in the control
% set to build a centroid from, and it is not used below.

%% Re-score controls with TDP z-score means and SDs
% score_proteins z-scores within its own table, which is wrong for
% 4 controls alone, so recompute the composite here with the TDP
% means and SDs. Raw components (disorder, kd, cf, plddt) are
% unchanged, only the z-scoring reference changes.
ztdp = @(x, m, s) (x-m)./s;
comp = (ztdp(Sc.disorder, mean(S.disorder), std(S.disorder,1)) ...
    + ztdp(-Sc.plddt, mean(-S.plddt), std(-S.plddt,1)) ...
    + ztdp(-Sc.kd, mean(-S.kd), std(-S.kd,1)) ...
    + ztdp(Sc.cf_helix, mean(S.cf_helix), std(S.cf_helix,1)))/4;
% Track A for controls, same six components, using the TDP refs.
% The IDR stretch for controls comes from C.max_idr_stretch,
% longest run of CA pLDDT below 50 in the control AlphaFold model.
compA = (ztdp(Sc.disorder, mean(S.disorder), std(S.disorder,1)) ...
    + ztdp(-Sc.plddt, mean(-S.plddt), std(-S.plddt,1)) ...
    + ztdp(-Sc.kd, mean(-S.kd), std(-S.kd,1)) ...
    + ztdp(Sc.cf_helix, mean(S.cf_helix), std(S.cf_helix,1)) ...
    + ztdp(C.max_idr_stretch, mean(S.max_idr_stretch), std(S.max_idr_stretch,1)) ...
    + ztdp(Sc.gelation_proxy, mean(S.gelation_proxy), std(S.gelation_proxy,1)))/6;

fprintf('Calibration controls, scored on the TDP scale:\n');
for i = 1:height(C)
    rank = 1 + sum(S.composite > comp(i));
    rankA = 1 + sum(S.track_a_score > compA(i));
    fprintf('  %s %s composite=%.3f, would rank %d of %d; track_a=%.3f, would rank %d of %d\n', ...
        C.accession(i), C.note(i), comp(i), rank, height(T)+1, compA(i), rankA, height(T)+1);
end
fprintf('TDP range for reference: top %.3f, bottom %.3f, CAHS mean %.3f\n', ...
    max(S.composite), min(S.composite), mean(S.composite(strcmp(S.family,'CAHS'))));
