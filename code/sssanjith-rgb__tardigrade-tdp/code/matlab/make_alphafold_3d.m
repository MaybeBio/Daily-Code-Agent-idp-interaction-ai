function make_alphafold_3d()
% make_alphafold_3d  3D AlphaFold views.
% Run after tardigrade_pipeline, from tardigrade-tdp/matlab.
% Plots the C-alpha trace of three proteins, coloured by pLDDT
% (the B-factor column in the AlphaFold PDB), so the viewer can
% see disorder at a glance: low pLDDT, blue, loose and open;
% high pLDDT, yellow/red, tight and folded.
% Proteins:
%   A0A0E4AVP3  LEAM, top ranked, pLDDT mean 44, most disordered
%   P0CU43     CAHS, ranked 3rd, pLDDT mean 72, helix-prone
%   P0CU39     SAHS, ranked last, pLDDT mean 90, ordered and folded
% PDBs are in ../data/raw/alphafold_pdb/, downloaded from AlphaFold DB.
% Outputs: ../figures/fig5_alphafold_3d.png (300 dpi via print)
%          ../figures/fig5_alphafold_3d_<accession>.png, one per protein

if ~exist('../figures','dir'), mkdir('../figures'); end
%% Three proteins, three mechanisms
% LEAM tops the ranking and is most disordered, CAHS is helix-prone
% and ranked 3rd, SAHS is ordered and ranked last. Together they show
% why the disorder-driven score ranks them the way it does.
accs = {'A0A0E4AVP3','P0CU43','P0CU39'};
labels = {'LEAM A0A0E4AVP3, top ranked, disordered', ...
          'CAHS P0CU43, ranked 3rd, helix-prone', ...
          'SAHS P0CU39, ranked last, ordered'};
f = figure('Visible','off','Position',[100 100 1200 450]);
%% Read each AlphaFold PDB, plot its C-alpha trace in 3D
% The B-factor column in an AlphaFold PDB is the pLDDT, so each
% C-alpha atom is coloured by confidence. Low pLDDT is blue and loose,
% high pLDDT is yellow and red and tight. The grey line joins the
% atoms in sequence order, so the shape is the chain, not a cloud.
for k = 1:3
    pdbfile = sprintf('../data/raw/alphafold_pdb/AF-%s-F1-model_v6.pdb', accs{k});
    assert(isfile(pdbfile), 'Missing PDB %s', pdbfile);
    xyz = []; plddt = [];
    fid = fopen(pdbfile,'r');
    while ~feof(fid)
        line = fgetl(fid);
        if numel(line) >= 66 && startsWith(line,'ATOM') && contains(line,' CA ')
            xyz(end+1,:) = [str2double(line(31:38)), str2double(line(39:46)), str2double(line(47:54))]; %#ok<AGROW>
            plddt(end+1,1) = str2double(line(61:66)); %#ok<AGROW>
        end
    end
    fclose(fid);
    ax = subplot(1,3,k);
    scatter3(ax, xyz(:,1), xyz(:,2), xyz(:,3), 18, plddt, 'filled');
    hold(ax,'on');
    plot3(ax, xyz(:,1), xyz(:,2), xyz(:,3), 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5);
    hold(ax,'off');
    colormap(ax, jet); caxis(ax,[0 100]); colorbar(ax);
    title(ax, labels{k}, 'FontSize', 10);
    xlabel(ax,'x'); ylabel(ax,'y'); zlabel(ax,'z');
    axis(ax,'equal'); grid(ax,'on'); view(ax, 45, 20);
    fprintf('%s: %d CA atoms, mean pLDDT %.1f\n', accs{k}, numel(plddt), mean(plddt));
    % one clean view per protein
    f2 = figure('Visible','off','Position',[100 100 600 500]);
    scatter3(xyz(:,1), xyz(:,2), xyz(:,3), 24, plddt, 'filled');
    hold on; plot3(xyz(:,1), xyz(:,2), xyz(:,3), 'Color', [0.5 0.5 0.5], 'LineWidth', 0.7); hold off;
    colormap(jet); caxis([0 100]); colorbar;
    title(labels{k});
    xlabel('x'); ylabel('y'); zlabel('z');
    axis equal; grid on; view(45,20);
    print(f2, sprintf('../figures/fig5_alphafold_3d_%s.png', accs{k}), '-dpng', '-r300');
    close(f2);
end
print(f, '../figures/fig5_alphafold_3d.png', '-dpng', '-r300');
close(f);
fprintf('3D AlphaFold figures saved to ../figures/\n');
end
