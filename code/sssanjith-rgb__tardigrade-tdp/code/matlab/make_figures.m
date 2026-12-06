function make_figures(T, S, outdir)
if nargin < 3, outdir = '../figures'; end
% make_figures  Figures, saved to ../figures/
% Fig 1: per-residue disorder profile heatmap (all proteins)
% Fig 2: composite score by family (bar, sorted)
% Fig 3: validation plot, composite vs LDH activity (family level)
% Fig 4: pLDDT vs disorder scatter, coloured by family
% All figures are 300 dpi PNGs. No toolbox calls except basic graphics.

if ~exist(outdir,'dir'), mkdir(outdir); end
%% Sort by composite, so every figure uses the same ranked order
[~, order] = sort(S.composite,'descend');
S2 = S(order,:);
T2 = T(order,:);

%% Fig 1 disorder heatmap
% Each row is one protein, each column one residue position, colour is
% the 9-residue smoothed disorder propensity. Pad profiles to max length
% with NaN, so shorter proteins leave blank space on the right.
maxL = max(S2.length);
M = NaN(height(S2), maxL);
for i = 1:height(S2)
    prof = S2.disorder_profile{i};
    M(i,1:numel(prof)) = prof;
end
f = figure('Visible','off','Position',[100 100 900 500]);
imagesc(M); colorbar; colormap(parula);
xlabel('Residue position'); ylabel('Protein (ranked by composite)');
set(gca,'YTick',1:height(S2),'YTickLabel',cellstr(S2.accession));
title('Per-residue disorder propensity (9-residue smoothed)');
saveas(f, fullfile(outdir, 'fig1_disorder_heatmap.png'));
close(f);

%% Fig 2 composite ranking bar
% One bar per protein in ranked order, with a dashed line at zero.
% Bars above zero are more vitrification-prone than the family average.
f = figure('Visible','off','Position',[100 100 900 500]);
bar(S2.composite);
set(gca,'XTick',1:height(S2),'XTickLabel',cellstr(S2.accession),'XTickLabelRotation',45);
ylabel('Composite vitrification score (z-score mean)');
title('TDP ranking by composite score');
yline(0,'--');
saveas(f, fullfile(outdir, 'fig2_composite_ranking.png'));
close(f);

%% Fig 3 LDH validation, family level only
% Log scale on y, because LDH alone is under 1 percent and CAHS is 100.
% This is a qualitative check, not a per-protein correlation.
% LDH alone 0.5 percent, trehalose/BSA about 10 percent,
% CAHS 100 percent at sufficient concentration (Boothby 2017 Fig 6C).
% x is the CAHS family mean composite; controls have no TDP score,
% so they are plotted at x = 0 for reference only. This is a
% qualitative check, not a per-protein correlation.
f = figure('Visible','off','Position',[100 100 600 450]);
% Controls have no TDP score, so they sit at x = 0, 0.05 and 0.15
% only to keep their labels from overlapping. See pipeline header.
semilogy([0 0.05 0.15 mean(S.composite(strcmp(S.family,'CAHS')))], [0.5 10 10 100], 'o', 'MarkerSize', 10, 'LineWidth', 2, 'LineStyle', 'none');
text(0.02, 0.5, 'LDH alone'); text(0.07, 10, 'Trehalose'); text(0.17, 10, 'BSA');
text(mean(S.composite(strcmp(S.family,'CAHS')))+0.02, 100, 'CAHS');
xlabel('Composite score (controls plotted at 0 for reference)');
ylabel('LDH activity after drying and rehydration (%)');
title('LDH validation, family level (Boothby et al 2017)');
grid on;
saveas(f, fullfile(outdir, 'fig3_ldh_validation.png'));
close(f);

%% Fig 4 pLDDT vs disorder, by family
% Scatter of disorder fraction against AlphaFold mean pLDDT, coloured
% by family. Ordered SAHS sit high on pLDDT, disordered LEAM and CAHS
% sit low, which is the visual form of the composite score.
f = figure('Visible','off','Position',[100 100 600 450]);
fams = unique(S.family); cols = lines(numel(fams)); hold on;
for k = 1:numel(fams)
    m = strcmp(S.family, fams(k));
    scatter(S.disorder(m), S.plddt(m), 60, cols(k,:), 'filled', 'DisplayName', char(fams(k)));
end
legend('show','Location','best');
xlabel('Disorder fraction (P,G,S,E,Q,K,R,A)'); ylabel('AlphaFold mean pLDDT');
title('Disorder vs AlphaFold confidence, by family');
grid on;
saveas(f, fullfile(outdir, 'fig4_plddt_vs_disorder.png'));
close(f);

%% Fig 6 Track A ranking bar
% One bar per protein in Track A order, with a dashed line at zero.
% Track A adds the longest IDR stretch and the gelation proxy to the
% v1 composite, so J7M3T1, with a 127-residue IDR stretch, ranks
% higher here than on v1 alone. Sorted by Track A here.
[~, orderA] = sort(S.track_a_score,'descend');
SA = S(orderA,:);
f = figure('Visible','off','Position',[100 100 900 500]);
bar(SA.track_a_score);
set(gca,'XTick',1:height(SA),'XTickLabel',cellstr(SA.accession),'XTickLabelRotation',45);
ylabel('Track A glass-forming score (z-score mean)');
title('TDP ranking by Track A score');
yline(0,'--');
saveas(f, fullfile(outdir, 'fig6_track_a_ranking.png'));
close(f);

%% Fig 7 IUPred3 vs disorder, with the 4 missing proteins left out
% Mean IUPred3 against disorder fraction. Four CAHS proteins have no
% IUPred3 mean, the server holds a stale UniProt snapshot for them,
% so they are not plotted here.
if ismember('iupred3_mean', T.Properties.VariableNames)
    m7 = ~isnan(T.iupred3_mean);
    f = figure('Visible','off','Position',[100 100 600 450]);
    scatter(S.disorder(m7), T.iupred3_mean(m7), 60, 'filled');
    hold on;
    for k = find(m7)'
        text(S.disorder(k)+0.01, T.iupred3_mean(k), T.accession(k), 'FontSize', 8);
    end
    hold off;
    xlabel('Disorder fraction (P,G,S,E,Q,K,R,A)'); ylabel('Mean IUPred3');
    title(sprintf('IUPred3 vs disorder fraction, %d proteins', sum(m7)));
    grid on;
    saveas(f, fullfile(outdir, 'fig7_iupred3_vs_disorder.png'));
    close(f);
end
fprintf('Figures saved to %s/\n', outdir);
end
