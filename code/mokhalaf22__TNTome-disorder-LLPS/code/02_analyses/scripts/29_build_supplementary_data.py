"""Builds Supplementary Data 1: every data table behind the manuscript, one sheet per table, with a first
sheet that defines each column.

Reads only result files written by the earlier scripts and by the first part (01_protein_table/).
Outputs: supplementary/Supplementary_Data_1.xlsx and the same tables as tab-separated text in supplementary/tsv/.
"""
import pandas as pd
from common import PART1, PART2, RES, EXTERNAL, uniprot_primary, clean_location

OUT = PART2 / 'supplementary'
(OUT / 'tsv').mkdir(parents=True, exist_ok=True)
rd = lambda p: pd.read_csv(p, sep='\t', low_memory=False)

# ------------------------------------------------------------------ S1: all TNTome proteins
s1 = rd(RES / 'S1_protein_table.tsv')
s1['pLLPS_source'] = s1.pLLPS_source.replace({'final run (highly disordered set)': 'original run (highly disordered proteins)'})
s1 = s1.merge(rd(RES / 'role_class_per_protein.tsv'), on='UniProt_ID', how='left', validate='one_to_one')
cols = list(s1.columns[:-1]); cols.insert(cols.index('Localization_primary') + 1, 'Role_class'); s1 = s1[cols]
assert s1.Role_class.notna().all()
ex = rd(RES / 'u2os_expression_per_protein.tsv').rename(columns={'median_nTPM_all_lines': 'Median_RNA_nTPM_cell_lines_HPA', 'U2OS_percentile_among_lines': 'U2OS_RNA_percentile_among_cell_lines',
                                                                 'log2_U2OS_over_median': 'log2_U2OS_over_median_cell_line', 'log2_other_osteosarcoma_over_median': 'log2_other_osteosarcoma_over_median_cell_line'})
EXP = ['Median_RNA_nTPM_cell_lines_HPA', 'U2OS_RNA_percentile_among_cell_lines', 'log2_U2OS_over_median_cell_line', 'log2_other_osteosarcoma_over_median_cell_line']
s1 = s1.merge(ex[['UniProt_ID', 'nTPM_U2OS'] + EXP], on='UniProt_ID', how='left', validate='one_to_one')
assert ((s1.nTPM_U2OS - s1.U2OS_RNA_nTPM_HPA).abs().fillna(0) < 1e-6).all() and (s1.nTPM_U2OS.isna() == s1.U2OS_RNA_nTPM_HPA.isna()).all()
cols = [c for c in s1.columns if c not in EXP + ['nTPM_U2OS']]; k = cols.index('U2OS_RNA_nTPM_HPA') + 1; s1 = s1[cols[:k] + EXP + cols[k:]]
KW = ['RNA_binding_UniProt_keyword', 'Translation_UniProt_keyword']
kwp = rd(RES / 'uniprot_keyword_rna_binding_per_protein.tsv')
s1 = s1.merge(kwp[['acc'] + KW], left_on='UniProt_ID', right_on='acc', how='left', validate='one_to_one').drop(columns='acc')
assert s1[KW].notna().all().all() and int(s1.RNA_binding_UniProt_keyword.sum()) == 166
cols = [c for c in s1.columns if c not in KW]; k = cols.index('Role_class') + 1; s1 = s1[cols[:k] + KW + cols[k:]]
PER = ['PPIDR_VLXT', 'PPIDR_VSL2B', 'PPIDR_VL3', 'PPIDR_IUPred_S', 'PPIDR_IUPred_L', 'PPIDR_PONDR_FIT']
S1_DEF = {
    'UniProt_ID': 'UniProt accession, as reported in the source dataset (Supplementary file 1 of Notario Manzano et al., eLife 2024)',
    'Gene': 'Primary gene name',
    'Protein_Name': 'UniProt protein name',
    'Length': 'Sequence length (residues)',
    'PPIDR_MDP': 'Percentage of predicted intrinsically disordered residues: residues with a consensus (mean disorder profile, MDP) score of at least 0.5. The consensus score is the per-residue arithmetic mean of the six predictors run by RIDAO, computed here from the six predictor columns of the RIDAO output and rounded to four decimals. Empty for TXNRD1 (Q16881), which RIDAO does not score',
    'Disorder_Classification': 'Class by PPIDR_MDP: Mostly Ordered (< 10%), Partially Disordered (10 to < 30%), Moderately Disordered (30 to < 50%), Highly Disordered (>= 50%)',
    'pLLPS': 'FuzDrop probability of liquid-liquid phase separation. Empty for the three proteins without a score (TMSB4X, TMSB10, TXNRD1)',
    'LLPS_driver': 'TRUE if pLLPS >= 0.60',
    'pLLPS_source': 'FuzDrop submission in which the score was obtained',
    'dCDF': 'Distance from the boundary of the cumulative distribution function (CDF) analysis (RIDAO)',
    'dCH': 'Distance from the boundary of the charge-hydropathy (CH) plot (RIDAO)',
    'CH_CDF_Quadrant': 'Quadrant of the CH-CDF plot, numbered as by Uversky and co-workers: Q1, ordered by both criteria; Q2, disordered by CDF and compact by CH (mixed); Q3, disordered by both; Q4, disordered by CH and ordered by CDF (unusual)',
    'Localization_primary': 'One location per protein, derived from the curated UniProt subcellular location (column UniProt_subcellular_location): the first-listed location decides, and proteins annotated in both nucleus and cytoplasm form their own class',
    'Role_class': 'One functional role class per protein, assigned in this order: structural machinery (location cell membrane / junction or cytoskeleton, and not RNA-binding); translation machinery (ribosomal protein, or annotated with translation); RNA-binding / RNA processing (GO molecular function RNA binding, or a biological process of mRNA splicing, mRNA processing or RNA processing); organelle (location mitochondrion or ER / Golgi / endo-lysosomal); other cytosolic and nuclear. The classes describe function; the source data do not identify cargo',
    'RNA_binding_UniProt_keyword': 'TRUE if the UniProt entry carries the keyword "RNA-binding" (accessed 14 December 2026); used for the comparison with the U2OS control (sheet S19_TNTome_membership)',
    'Translation_UniProt_keyword': 'TRUE if the UniProt entry carries the keyword "Ribosomal protein" or "Protein biosynthesis"',
    'Mean_iBAQ': 'Mean iBAQ intensity in the TNT preparations (source dataset)',
    'Log10_iBAQ': 'log10 of Mean_iBAQ',
    'Mean_Disorder_MDP': 'Mean of the per-residue MDP score over the sequence',
    'N_IDRs': 'Number of predicted intrinsically disordered regions (runs of residues with MDP >= 0.5)',
    'Longest_IDR_Length': 'Length of the longest predicted disordered region (residues)',
    'D2P2_Disorder_Pct': 'Percentage of residues in the D2P2 consensus disorder regions; empty if the protein was not submitted to or not found in D2P2',
    'STRING_Degree': 'Number of interaction partners in the STRING network of the 220 highly disordered predicted LLPS drivers (STRING v12.0, combined score >= 0.4); empty for proteins outside that network',
    'STRING_Is_Hub': 'TRUE for the 21 hub proteins of that network (top decile by degree)',
    'Is_Membrane': 'Compartment flag used in Section 3.7: keyword match on the Gene Ontology cellular-component annotation of the source dataset (GO_CC_src)',
    'Is_Nuclear': 'As Is_Membrane, for the nucleus',
    'Is_Cytoskeletal': 'As Is_Membrane, for the cytoskeleton',
    'Is_Exosome': 'As Is_Membrane, for extracellular exosomes',
    'Is_Ribosomal': 'As Is_Membrane, for the ribosome',
    'Is_Mitochondrial': 'As Is_Membrane, for the mitochondrion',
    'N_preps_detected': 'Number of the 12 TNT preparations in which the protein was detected (source dataset)',
    'GO_CC_src': 'Gene Ontology cellular-component annotation given in the source dataset',
    'GO_BP_src': 'Gene Ontology biological-process annotation given in the source dataset',
    'GO_MF_src': 'Gene Ontology molecular-function annotation given in the source dataset',
    'iBAQ_percentile': 'Percentile of Mean_iBAQ among the TNTome proteins (100 = most abundant)',
    'PPIDR_VLXT': 'Percentage of residues with a score >= 0.5 by PONDR VLXT',
    'PPIDR_VSL2B': 'As PPIDR_VLXT, by PONDR VSL2',
    'PPIDR_VL3': 'As PPIDR_VLXT, by PONDR VL3',
    'PPIDR_IUPred_S': 'As PPIDR_VLXT, by IUPred-Short',
    'PPIDR_IUPred_L': 'As PPIDR_VLXT, by IUPred-Long',
    'PPIDR_PONDR_FIT': 'As PPIDR_VLXT, by PONDR FIT',
    'loc_nucleus_any': 'TRUE if GO_CC_src contains a nuclear term (the loc_ columns are not exclusive)',
    'loc_cytoplasm_any': 'TRUE if GO_CC_src contains cytoplasm or cytosol',
    'loc_membrane_any': 'TRUE if GO_CC_src contains a plasma-membrane, cell-surface, junction or adhesion term',
    'loc_cytoskeleton_any': 'TRUE if GO_CC_src contains a cytoskeletal term',
    'loc_mitochondrion_any': 'TRUE if GO_CC_src contains a mitochondrial term',
    'loc_er_golgi_any': 'TRUE if GO_CC_src contains endoplasmic reticulum or Golgi',
    'loc_ribosome_any': 'TRUE if GO_CC_src contains a ribosomal term',
    'loc_exosome_any': 'TRUE if GO_CC_src contains extracellular exosome or extracellular vesicle',
    'Localization_GO_keyword': 'One location per protein from the loc_ columns, assigned in a fixed order of priority',
    'UniProt_subcellular_location': 'Curated subcellular location from UniProt (downloaded January 2026)',
    'Vesicle_comparison': 'Group in the comparison of the TNT fraction with the extracellular-vesicle fraction of the same cultures (Supplementary files 5 and 6 of the source study): TNT only, TNT > vesicles, TNT = vesicles, Vesicles > TNT, or Not in comparison',
    'TNT_only_constitutive': 'TRUE if the protein is on the "constitutive" TNT-only list of the source study',
    'Vesicle_comparison_filtered_list': 'TRUE if the protein is on the filtered comparison lists of the source study',
    'U2OS_copies_per_cell_Beck2011': 'Protein copies per whole U2OS cell (Beck et al., Mol Syst Biol 2011); empty if not quantified',
    'U2OS_RNA_nTPM_HPA': 'RNA expression in U2OS cells, normalized transcripts per million (Human Protein Atlas, cell-line RNA data)',
    'Median_RNA_nTPM_cell_lines_HPA': 'Median RNA expression (nTPM) of the gene across the 1,206 cell lines of the Human Protein Atlas',
    'U2OS_RNA_percentile_among_cell_lines': 'Percentage of the 1,206 cell lines in which the gene is less expressed than in U2OS',
    'log2_U2OS_over_median_cell_line': 'log2(nTPM + 1) in U2OS minus the median of log2(nTPM + 1) over all cell lines',
    'log2_other_osteosarcoma_over_median_cell_line': 'Mean of log2(nTPM + 1) over the six other osteosarcoma lines (SaOS-2, MG-63, HOS, 143B, SJSA-1, G-292 clone A141B1) minus the median over all cell lines',
    'ELM_motif_matches': 'Number of ELM motif instances; searched only for the 16 most disordered proteins (PPIDR > 97%)',
    'Is_TrEMBL_entry': 'TRUE if the accession is an unreviewed UniProt (TrEMBL) entry',
}
S1_DEF['PPIDR_server_MDP_column'] = 'For reference only, not used in any analysis: PPIDR computed from the MDP column printed by the RIDAO server. For some proteins that column is not the mean of the six predictors (see Server_MDP_is_six_predictor_mean), so the consensus was recomputed (PPIDR_MDP)'
S1_DEF['Server_MDP_is_six_predictor_mean'] = 'TRUE if the MDP column printed by the RIDAO server equals the mean of the six predictors for this protein; FALSE if it equals the sum of five predictors (all but PONDR VL3) divided by six'
assert set(S1_DEF) == set(s1.columns), ([c for c in s1.columns if c not in S1_DEF], [c for c in S1_DEF if c not in s1.columns])
S1_DEF = {c: S1_DEF[c] for c in s1.columns}

# ------------------------------------------------------------------ S2: disorder extremes (Table 4)
ex = rd(RES / 'extreme_lists.tsv')                                  # the two lists of Table 4 (23_extreme_lists.py)
s2 = ex[['Group', 'UniProt_ID']].merge(s1[['UniProt_ID', 'Gene', 'Protein_Name', 'Length', 'PPIDR_MDP', 'Disorder_Classification', 'dCDF', 'dCH',
                                             'CH_CDF_Quadrant', 'pLLPS', 'LLPS_driver', 'ELM_motif_matches']], on='UniProt_ID', how='left')
dis, ordd = s2[s2.Group.str.contains('most disordered')], s2[s2.Group.str.contains('most ordered')]
assert s2.Gene.notna().all() and s2.UniProt_ID.is_unique and len(dis) == 16 and len(ordd) == 17
assert set(dis.UniProt_ID) == set(s1[s1.PPIDR_MDP > 97].UniProt_ID) and set(ordd.UniProt_ID) == set(s1[s1.PPIDR_MDP < 0.5].UniProt_ID)
assert int((s1.PPIDR_MDP == 0).sum()) == 9 and dis.ELM_motif_matches.notna().all()
S2_DEF = {'Group': 'The 16 proteins with PPIDR_MDP above 97% and the 17 proteins with PPIDR_MDP below 0.5% (Table 4 of the manuscript). Nine proteins have PPIDR_MDP = 0%; all are listed',
          **{c: 'As in sheet S1_TNTome_proteins' for c in s2.columns if c != 'Group'}}

# ------------------------------------------------------------------ S3, S4: ELM motifs of the 16 most disordered proteins
gene = dict(zip(s1.UniProt_ID, s1.Gene))
el = rd(PART1 / 'elm_results' / 'elm_detailed_motifs.tsv')
el.insert(0, 'Gene', el.UniProt_ID.map(gene))
s3 = el[['UniProt_ID', 'Gene', 'elm_identifier', 'start', 'stop', 'is_annotated', 'is_phiblastmatch', 'is_filtered', 'phiblast', 'topodomfilter', 'taxonfilter', 'structure']]
S3_DEF = {'UniProt_ID': 'UniProt accession', 'Gene': 'Primary gene name', 'elm_identifier': 'ELM motif class; the prefix gives the type (CLV, DEG, DOC, LIG, MOD, TRG)',
          'start': 'First residue of the instance', 'stop': 'Last residue of the instance',
          'is_annotated': 'TRUE if the instance is experimentally annotated in ELM', 'is_phiblastmatch': 'ELM output field: instance supported by a PHI-BLAST match to an annotated instance',
          'is_filtered': 'ELM output field: TRUE if any ELM filter flags the instance', 'phiblast': 'ELM output field (PHI-BLAST)',
          'topodomfilter': 'ELM output field: flagged by the topology and domain filter', 'taxonfilter': 'ELM output field: flagged by the taxonomic filter',
          'structure': 'ELM output field: flagged by the structure filter'}
md = rd(RES / 'motif_density_most_disordered.tsv')
sh = rd(RES / 'motif_shuffled_control_most_disordered.tsv')
s4 = md.merge(sh[['Gene', 'regex_matches', 'shuffled_mean', 'shuffled_sd', 'observed_over_shuffled', 'z', 'empirical_p']], on='Gene', how='left')
assert len(s4) == 16 and int(s4.motif_instances.sum()) == len(s3) == 1679
S4_DEF = {'UniProt_ID': 'UniProt accession', 'Gene': 'Primary gene name', 'Length': 'Sequence length (residues)', 'PPIDR': 'PPIDR_MDP (%)',
          'motif_instances': 'ELM motif instances returned by the ELM server', 'instances_after_taxon_filter': 'Instances not flagged by the ELM taxonomic filter (column taxonfilter of sheet S3_ELM_instances)',
          'distinct_classes': 'Number of distinct ELM classes among the instances', 'instances_per_100_residues': 'motif_instances per 100 residues',
          'classes_per_100_residues': 'distinct_classes per 100 residues',
          'n_CLV': 'Instances of cleavage-site classes', 'n_DEG': 'Instances of degradation classes', 'n_DOC': 'Instances of docking classes',
          'n_LIG': 'Instances of ligand-binding classes', 'n_MOD': 'Instances of post-translational modification classes', 'n_TRG': 'Instances of targeting classes',
          'residues_covered_pct': 'Percentage of residues covered by at least one instance', 'mean_depth_on_covered': 'Mean number of instances per covered residue',
          'max_depth': 'Largest number of instances covering one residue', 'instances_overlapping_another_pct': 'Percentage of instances that overlap another instance',
          'instances_fully_in_disorder_pct': 'Percentage of instances lying entirely in residues with MDP >= 0.5', 'experimentally_annotated': 'Number of experimentally annotated instances',
          'regex_matches': 'Matches of the ELM class patterns found by our own scan of the native sequence (used for the shuffled-sequence control)',
          'shuffled_mean': 'Mean number of matches in 200 shuffled copies of the sequence', 'shuffled_sd': 'Standard deviation over the 200 shuffled copies',
          'observed_over_shuffled': 'regex_matches divided by shuffled_mean', 'z': '(regex_matches - shuffled_mean) / shuffled_sd',
          'empirical_p': '(k + 1) / (200 + 1), where k is the number of the 200 shuffled copies with at least as many matches as the native sequence'}

# ------------------------------------------------------------------ S5, S6: STRING network of the 220 highly disordered predicted drivers
nm = rd(PART1 / 'string_results' / 'string_network_metrics.tsv')
s5 = nm.rename(columns={'query_id': 'UniProt_ID', 'gene_name': 'Gene', 'network_degree': 'Degree', 'is_hub': 'Is_Hub', 'string_id': 'STRING_ID'})
s5 = s5[['UniProt_ID', 'Gene', 'STRING_ID', 'Degree', 'Is_Hub']].merge(s1[['UniProt_ID', 'PPIDR_MDP', 'pLLPS', 'Localization_primary']], on='UniProt_ID', how='left')
dcm = rd(RES / 'network_driver_communities_per_protein_v12_0.tsv')
s5 = s5.merge(dcm[['stringId', 'Community_driver_network']].rename(columns={'stringId': 'STRING_ID'}), on='STRING_ID', how='left', validate='one_to_one')
s5['STRING_name'] = s5.Gene
s5['Gene'] = s5.UniProt_ID.map(gene)
assert s5.Gene.notna().all()
s5 = s5[['UniProt_ID', 'Gene', 'STRING_ID', 'STRING_name', 'Degree', 'Is_Hub', 'Community_driver_network', 'PPIDR_MDP', 'pLLPS', 'Localization_primary']]
assert s5.Community_driver_network.value_counts().sort_index().tolist() == [64, 57, 45, 34, 7] and s5[s5.Is_Hub == True].Community_driver_network.value_counts().to_dict() == {'D1': 17, 'D3': 2, 'D4': 2}
s5 = s5.sort_values(['Degree', 'Gene'], ascending=[False, True])
S5_DEF = {'UniProt_ID': 'UniProt accession; where two TNTome entries map to the same STRING protein, one represents it (TPM1: P09493 also for H7BYY1; EEF1D: E9PL71 also for P29692)', 'Gene': 'Primary gene name (UniProt), as in sheet S1_TNTome_proteins', 'STRING_ID': 'STRING protein identifier', 'STRING_name': 'Preferred name of the protein in STRING v12.0, where it differs from the UniProt gene name', 'Degree': 'Number of interaction partners in the network',
          'Is_Hub': 'TRUE for the 21 hub proteins (top decile by degree; Table 8)', 'Community_driver_network': 'Community of the driver network (D1 to D5; Louvain algorithm on the largest connected component of 207 proteins; empty for the three proteins outside it; sheet S17_Network_communities)', 'PPIDR_MDP': 'As in sheet S1_TNTome_proteins', 'pLLPS': 'As in sheet S1_TNTome_proteins',
          'Localization_primary': 'As in sheet S1_TNTome_proteins'}
s6 = rd(RES / 'S_edges_driver_network_v12_0.tsv')
rep = {a: s5.UniProt_ID[s5.STRING_name == g].item() for a, g in pd.concat([s6[['UniProt_A', 'Gene_A']].set_axis(['a', 'g'], axis=1), s6[['UniProt_B', 'Gene_B']].set_axis(['a', 'g'], axis=1)]).drop_duplicates().itertuples(index=False) if a not in set(s5.UniProt_ID)}
assert rep == {'H7BYY1': 'P09493', 'P29692': 'E9PL71'}, rep
s6[['UniProt_A', 'UniProt_B']] = s6[['UniProt_A', 'UniProt_B']].replace(rep)
s6['Gene_A'], s6['Gene_B'] = s6.UniProt_A.map(gene), s6.UniProt_B.map(gene)
assert set(s6.UniProt_A) | set(s6.UniProt_B) <= set(s5.UniProt_ID) and s6[['Gene_A', 'Gene_B']].notna().all().all()
assert len(s5) == 210 and int(s5.Is_Hub.sum()) == 21 and len(s6) == 2221 and int(s5.Degree.sum()) == 2 * len(s6)
S6_DEF = {'UniProt_A': 'UniProt accession of the first protein', 'UniProt_B': 'UniProt accession of the second protein', 'Gene_A': 'Primary gene name (UniProt) of the first protein',
          'Gene_B': 'Primary gene name (UniProt) of the second protein', 'combined_score': 'STRING combined confidence score (0 to 1); the network keeps edges with a score >= 0.4',
          'experimental': 'STRING score of the experimental evidence channel', 'database': 'STRING score of the curated-database channel', 'textmining': 'STRING score of the text-mining channel',
          'coexpression': 'STRING score of the co-expression channel', 'neighborhood': 'STRING score of the gene-neighborhood channel', 'fusion': 'STRING score of the gene-fusion channel',
          'cooccurrence': 'STRING score of the phylogenetic co-occurrence channel'}

# ------------------------------------------------------------------ S7, S8: functional enrichment of the same 220 proteins
ECOLS = ['category', 'term', 'description', 'number_of_genes', 'number_of_genes_in_background', 'p_value', 'fdr', 'preferredNames']
s7 = rd(PART1 / 'string_results' / 'string_enrichment_all.tsv')[ECOLS].sort_values(['category', 'fdr'])
s8 = rd(RES / 'string_enrichment_drivers_vs_tntome_v12_0.tsv')[ECOLS].sort_values(['category', 'fdr'])
assert len(s7) == 706
E_DEF = {'category': 'Annotation source as named by STRING (Process, Function and Component are Gene Ontology; RCTM is Reactome)', 'term': 'Term identifier', 'description': 'Term name',
         'number_of_genes': 'Proteins of the set annotated with the term', 'number_of_genes_in_background': 'Proteins of the background annotated with the term',
         'p_value': 'Enrichment p value (STRING)', 'fdr': 'False discovery rate (Benjamini-Hochberg, STRING); terms with FDR < 0.05 are listed',
         'preferredNames': 'Gene names of the proteins of the set annotated with the term'}

# ------------------------------------------------------------------ S9, S10: compartment tables and network thresholds
c1 = rd(RES / 'compartment_contingency_tables.tsv')
c2 = rd(RES / 'alldrivers_compartments.tsv')
c2 = c2[~c2.comparison.str.startswith('DHD')]                       # the comparison of the 220 drivers with the other 957 proteins is already in the first table
s9 = pd.concat([c1, c2], ignore_index=True)
assert len(s9) == 30
S9_DEF = {'comparison': 'The two groups compared', 'compartment': 'Compartment flag of sheet S1_TNTome_proteins (Is_ columns)', 'group_in': 'Proteins of the first group in the compartment',
          'group_out': 'Proteins of the first group not in the compartment', 'rest_in': 'Proteins of the second group in the compartment', 'rest_out': 'Proteins of the second group not in the compartment',
          'group_pct': 'Percentage of the first group in the compartment', 'rest_pct': 'Percentage of the second group in the compartment',
          'all_TNTome_pct': 'Percentage of all TNTome proteins in the compartment', 'odds_ratio': 'Odds ratio of the 2 x 2 table',
          'ci95_low': 'Lower limit of the 95% confidence interval of the odds ratio', 'ci95_high': 'Upper limit of the 95% confidence interval',
          'fisher_p': "Two-sided Fisher's exact test", 'fdr': 'Benjamini-Hochberg adjustment over the six compartments of the comparison'}
s10 = rd(RES / 'network_thresholds_v12_0.tsv')
S10_DEF = {'network': 'Edges kept', 'nodes': 'Proteins with at least one edge', 'edges': 'Number of edges', 'mean_degree': 'Mean degree', 'n_hubs': 'Hubs at this threshold (top decile by degree)',
           'original_hubs_retained': 'Number of the 21 hubs of the manuscript network that are hubs at this threshold',
           'top21_overlap': 'Number of the 21 hubs among the 21 proteins of highest degree at this threshold',
           'degree_rank_correlation': 'Spearman correlation of degree with the manuscript network', 'largest_component': 'Proteins in the largest connected component'}

# ------------------------------------------------------------------ S11: U2OS control
ct = rd(RES / 'u2os_control_ridao.tsv')
mem = rd(RES / 'u2os_control_strata_membership.tsv')
mem = mem[mem.set == 'control'][['acc', 'copies', 'stratum']]
fz = rd(RES / 'fuzdrop_control_per_protein.tsv')[['acc', 'pLLPS', 'LLPS_driver', 'sampling_weight']]
s11 = ct.merge(mem, on='acc', how='left').merge(fz, on='acc', how='left')
s11['FuzDrop_sample'] = s11.pLLPS.notna()
loc = rd(EXTERNAL / 'uniprot_location_u2os_control_2026-12' / 'uniprot_location_u2os_control.tsv')
loc['Localization_primary'] = clean_location(loc['Subcellular location [CC]']).map(uniprot_primary)
s11 = s11.merge(loc[['Entry', 'Localization_primary']], left_on='acc', right_on='Entry', how='left', validate='one_to_one')
assert s11.Localization_primary.notna().all()
s11 = s11.rename(columns={'acc': 'UniProt_ID', 'copies': 'U2OS_copies_per_cell_Beck2011', 'stratum': 'Abundance_stratum', 'sampling_weight': 'Sampling_weight'})
s11 = s11.merge(kwp[['acc'] + KW], left_on='UniProt_ID', right_on='acc', how='left', validate='one_to_one').drop(columns='acc')
assert s11[KW].notna().all().all()
s11 = s11[['UniProt_ID', 'Length', 'U2OS_copies_per_cell_Beck2011', 'Abundance_stratum', 'PPIDR_MDP', 'Disorder_Classification', 'Mean_Disorder_MDP'] + PER +
          ['N_IDRs', 'Longest_IDR_Length', 'dCDF', 'dCH', 'CH_CDF_Quadrant', 'Localization_primary'] + KW + ['FuzDrop_sample', 'pLLPS', 'LLPS_driver', 'Sampling_weight']]
assert len(s11) == 6182 and int(s11.FuzDrop_sample.sum()) == 1197 and s11.Abundance_stratum.notna().all() and not s11.UniProt_ID.isin(s1.UniProt_ID).any()
n_str, n_smp = s11.groupby('Abundance_stratum').size(), s11[s11.FuzDrop_sample].groupby('Abundance_stratum').size()
chk = s11[s11.FuzDrop_sample].assign(w=lambda d: d.Abundance_stratum.map(n_str / n_smp))
assert (chk.w - chk.Sampling_weight).abs().max() < 1e-3
S11_DEF = {'UniProt_ID': 'UniProt accession of a protein quantified in whole U2OS cells (Beck et al., Mol Syst Biol 2011) that is not part of the TNTome',
           'Length': 'Sequence length (residues)', 'U2OS_copies_per_cell_Beck2011': 'Protein copies per whole U2OS cell',
           'Abundance_stratum': 'Abundance stratum, 1 (least abundant) to 10; the boundaries are the deciles of copies per cell among the TNTome proteins',
           **{c: 'As in sheet S1_TNTome_proteins' for c in ['PPIDR_MDP', 'Disorder_Classification', 'Mean_Disorder_MDP'] + PER + ['N_IDRs', 'Longest_IDR_Length', 'dCDF', 'dCH', 'CH_CDF_Quadrant']},
           'Localization_primary': 'One location per protein, assigned from the curated UniProt subcellular location (accessed 14 December 2026) by the rule used for the TNTome',
           **{c: 'As in sheet S1_TNTome_proteins' for c in KW},
           'FuzDrop_sample': 'TRUE for the 1,197 control proteins submitted to FuzDrop (stratified random sample)', 'pLLPS': 'FuzDrop probability of liquid-liquid phase separation (sampled proteins only)',
           'LLPS_driver': 'TRUE if pLLPS >= 0.60', 'Sampling_weight': 'Number of control proteins in the abundance stratum divided by the number sampled from it'}

# ------------------------------------------------------------------ S12: membrane reference set
mb = rd(RES / 'control_membrane_set_annotated.tsv')
s12 = mb.rename(columns={'acc': 'UniProt_ID', 'in_TNTome': 'In_TNTome', 'in_Beck_U2OS': 'In_U2OS_proteome_Beck2011', 'nTPM_U2OS': 'U2OS_RNA_nTPM_HPA'})
s12['Expressed_in_U2OS'] = s12.U2OS_RNA_nTPM_HPA >= 1
s12 = s12.rename(columns={'HPA_predicted_membrane': 'HPA_predicted_membrane_protein', 'HPA_plasma_membrane': 'HPA_plasma_membrane_location'})
s12 = s12[['UniProt_ID', 'Gene', 'Ensembl', 'Length', 'PPIDR_MDP', 'PPIDR_VSL2B', 'PPIDR_IUPred_L', 'In_TNTome', 'In_U2OS_proteome_Beck2011', 'U2OS_RNA_nTPM_HPA', 'Expressed_in_U2OS',
           'HPA_predicted_membrane_protein', 'HPA_plasma_membrane_location']]
assert len(s12) == 2789 and int(s12.Expressed_in_U2OS.sum()) == 1984 and int(s12.HPA_predicted_membrane_protein.sum()) == 1158 and int(s12.HPA_plasma_membrane_location.sum()) == 661
S12_DEF = {'UniProt_ID': 'UniProt accession of a protein of the membrane reference set (Human Protein Atlas search "cellular membrane")', 'Gene': 'Gene name', 'Ensembl': 'Ensembl gene identifier',
           'Length': 'Sequence length (residues)', 'PPIDR_MDP': 'As in sheet S1_TNTome_proteins', 'PPIDR_VSL2B': 'As in sheet S1_TNTome_proteins', 'PPIDR_IUPred_L': 'As in sheet S1_TNTome_proteins',
           'In_TNTome': 'TRUE if the protein is also a TNTome protein', 'In_U2OS_proteome_Beck2011': 'TRUE if the protein was quantified in whole U2OS cells (Beck et al., 2011)',
           'U2OS_RNA_nTPM_HPA': 'RNA expression in U2OS cells, normalized transcripts per million (Human Protein Atlas, version 26.0)',
           'Expressed_in_U2OS': 'TRUE if U2OS_RNA_nTPM_HPA >= 1',
           'HPA_predicted_membrane_protein': 'TRUE if the protein class of the Human Protein Atlas includes "Predicted membrane proteins"',
           'HPA_plasma_membrane_location': 'TRUE if the subcellular location of the Human Protein Atlas includes the plasma membrane'}

# ------------------------------------------------------------------ S20: the TNTome against subsets of the membrane reference set
s20 = rd(RES / 'control_membrane_variants.tsv').rename(columns={'predictor': 'Predictor', 'set': 'Set', 'pct_Mostly Ordered': 'pct_mostly_ordered', 'pct_Partially Disordered': 'pct_partially_disordered',
                                                              'pct_Moderately Disordered': 'pct_moderately_disordered', 'pct_Highly Disordered': 'pct_highly_disordered',
                                                              'chi2': 'chi_square', 'chi2_p': 'chi_square_p', 'mannwhitney_p': 'Mann_Whitney_p',
                                                              'high_dis_OR_TNTome': 'highly_disordered_odds_ratio_TNTome', 'high_dis_fisher_p': 'highly_disordered_Fisher_p'})
s20['Predictor'] = s20.Predictor.map({'MDP': 'RIDAO consensus (MDP)', 'VSL2B': 'PONDR VSL2', 'IUPred_L': 'IUPred-Long'})
s20['Set'] = s20.Set.str.replace('HPA ', 'Atlas ', regex=False).str.replace('(Beck)', '(Beck et al., 2011)', regex=False).str.replace('All (as in the manuscript)', 'Membrane reference set, all', regex=False)
assert len(s20) == 33 and s20.Predictor.notna().all() and int(s20[(s20.Predictor == 'RIDAO consensus (MDP)') & (s20.Set == 'Expressed in U2OS (nTPM >= 1)')].n.iloc[0]) == 1984
S20_DEF = {'Predictor': 'Disorder predictor used for the four classes and for PPIDR', 'Set': 'The TNTome, the membrane reference set, or a subset of the reference set (sheet S12_Membrane_reference)',
           'n': 'Number of proteins with a prediction', 'pct_mostly_ordered': 'Percentage with PPIDR < 10%', 'pct_partially_disordered': 'Percentage with 10% <= PPIDR < 30%',
           'pct_moderately_disordered': 'Percentage with 30% <= PPIDR < 50%', 'pct_highly_disordered': 'Percentage with PPIDR >= 50%', 'median_PPIDR': 'Median PPIDR (%)',
           'chi_square': 'Chi-square statistic of the four classes, TNTome against the set', 'chi_square_p': 'p value of that test', 'Mann_Whitney_p': 'Mann-Whitney U test of PPIDR, TNTome against the set',
           'highly_disordered_odds_ratio_TNTome': 'Odds ratio of being highly disordered, TNTome against the set', 'highly_disordered_Fisher_p': "Fisher's exact test of that odds ratio"}

# ------------------------------------------------------------------ S13, S14: cellular location and role class
s13 = rd(RES / 'location_role_table.tsv')
assert len(s13) == 15 and int(s13[s13.stratification == 'curated location'].n.sum()) == 1177 == int(s13[s13.stratification == 'role class'].n.sum()) and int(s13.hubs.sum()) == 42
S13_DEF = {'stratification': 'Curated location (column Localization_primary of sheet S1_TNTome_proteins) or role class (column Role_class)', 'group': 'Location or role class',
           'n': 'TNTome proteins in the group', 'median_PPIDR': 'Median PPIDR_MDP (%)', 'highly_disordered': 'Proteins with PPIDR_MDP >= 50%',
           'pct_highly_disordered': 'Highly disordered proteins as a percentage of the proteins with disorder predictions', 'pct_mostly_ordered': 'Proteins with PPIDR_MDP < 10%, same denominator',
           'n_scored': 'Proteins with a FuzDrop score', 'drivers': 'Predicted LLPS drivers (pLLPS >= 0.60)', 'pct_drivers': 'Predicted drivers as a percentage of the scored proteins',
           'median_pLLPS': 'Median pLLPS of the scored proteins', 'hubs': 'Hubs of the driver network (Table 8) in the group',
           'median_iBAQ_percentile': 'Median abundance percentile in the TNT preparations (column iBAQ_percentile of sheet S1_TNTome_proteins)',
           'n_in_vesicle_comparison': 'Proteins of the group in the comparison of the TNT and extracellular-vesicle fractions (source study, Supplementary files 5 and 6)',
           'pct_TNT_only_or_enriched': 'Of those, percentage detected only in, or more abundant in, the TNT fraction'}
s14 = rd(RES / 'location_control_comparison.tsv')
assert len(s14) == 10 and int(s14.n_TNTome.sum()) == 1176 and int(s14.n_control.sum()) == 6182 and int(s14.n_sampled_control.sum()) == 1197
S14_DEF = {'location': 'Curated location (Localization_primary)', 'n_TNTome': 'TNTome proteins with disorder predictions', 'n_control': 'U2OS control proteins (sheet S11_U2OS_control)',
           'median_PPIDR_TNTome': 'Median PPIDR_MDP (%), TNTome', 'median_PPIDR_control': 'Median PPIDR_MDP (%), control', 'mannwhitney_p': 'Mann-Whitney U test of PPIDR_MDP, TNTome against control',
           'pct_HD_TNTome': 'Highly disordered proteins (PPIDR_MDP >= 50%), percent of the TNTome proteins of the location', 'pct_HD_control': 'The same for the control',
           'HD_odds_ratio': 'Odds ratio for highly disordered, TNTome against control (unmatched)', 'HD_fisher_p': 'Fisher exact test of that table',
           'HD_odds_ratio_equal_abundance': 'Cochran-Mantel-Haenszel odds ratio across the ten strata of whole-cell abundance (proteins with copy numbers in Beck et al. 2011)',
           'HD_equal_abundance_p': 'Cochran-Mantel-Haenszel test', 'n_scored_TNTome': 'TNTome proteins with a FuzDrop score',
           'pct_drivers_TNTome': 'Predicted LLPS drivers (pLLPS >= 0.60), percent of the scored TNTome proteins', 'n_sampled_control': 'Control proteins of the location in the FuzDrop sample',
           'pct_drivers_control_weighted': 'Predicted drivers in the control (%), weighted by the sampling weights to the whole control',
           'driver_odds_ratio_equal_abundance': 'Cochran-Mantel-Haenszel odds ratio for predicted driver across the abundance strata', 'driver_equal_abundance_p': 'Cochran-Mantel-Haenszel test',
           'HD_fisher_fdr': 'HD_fisher_p adjusted over the nine locations with at least 10 TNTome proteins (Benjamini-Hochberg)', 'HD_equal_abundance_fdr': 'The same adjustment of HD_equal_abundance_p',
           'driver_equal_abundance_fdr': 'The same adjustment of driver_equal_abundance_p', 'mannwhitney_fdr': 'The same adjustment of mannwhitney_p'}

# ---- network of the whole TNTome, communities and TNT regulators
fn = rd(RES / 'network_full_degree_v12_0.tsv').rename(columns={'stringId': 'STRING_ID'})
s15 = fn.merge(s1[['UniProt_ID', 'PPIDR_MDP', 'Disorder_Classification', 'pLLPS', 'LLPS_driver', 'Localization_primary']], on='UniProt_ID', how='left', validate='one_to_one')
s15['Hub_of_driver_network'] = s15.STRING_ID.isin(set(s5.STRING_ID[s5.Is_Hub == True]))
s15 = s15[['UniProt_ID', 'Gene', 'STRING_ID', 'Degree_full_network', 'Community_full_network', 'Hub_of_driver_network', 'PPIDR_MDP', 'Disorder_Classification', 'pLLPS', 'LLPS_driver', 'Localization_primary']]
s15 = s15.sort_values(['Degree_full_network', 'Gene'], ascending=[False, True])
s16 = rd(RES / 'S_edges_full_tntome_network_v12_0.tsv')
assert set(s16.UniProt_A) | set(s16.UniProt_B) <= set(s15.UniProt_ID)
s16['Gene_A'], s16['Gene_B'] = s16.UniProt_A.map(gene), s16.UniProt_B.map(gene)
assert s16[['Gene_A', 'Gene_B']].notna().all().all()
assert len(s15) == 1167 and int((s15.Degree_full_network > 0).sum()) == 1160 and len(s16) == 43731 and int(s15.Degree_full_network.sum()) == 2 * len(s16) and int(s15.Hub_of_driver_network.sum()) == 21
assert s15.Community_full_network.value_counts().sort_index().tolist() == [384, 235, 170, 153, 116, 102]
S15_DEF = {'UniProt_ID': 'UniProt accession; where several TNTome entries map to the same STRING protein, the most abundant entry represents it', 'Gene': 'Primary gene name', 'STRING_ID': 'STRING protein identifier',
           'Degree_full_network': 'Number of interaction partners in the network of the whole TNTome (STRING v12.0, combined score >= 0.4)',
           'Community_full_network': 'Community of that network (F1 to F6; Louvain algorithm; empty for the seven proteins without an edge; sheet S17_Network_communities and Figure S6)',
           'Hub_of_driver_network': 'TRUE for the 21 hubs of the driver network (sheet S5_Network_proteins)', 'PPIDR_MDP': 'As in sheet S1_TNTome_proteins', 'Disorder_Classification': 'As in sheet S1_TNTome_proteins',
           'pLLPS': 'As in sheet S1_TNTome_proteins', 'LLPS_driver': 'As in sheet S1_TNTome_proteins', 'Localization_primary': 'As in sheet S1_TNTome_proteins'}
cd_, cf_ = rd(RES / 'network_communities_drivers_v12_0.tsv'), rd(RES / 'network_communities_full_v12_0.tsv')
cd_ = cd_.assign(network='LLPS-driver network', pct_highly_disordered=100.0, n_drivers=cd_['size'])      # every protein of this network is a highly disordered predicted driver by construction
s17 = pd.concat([cd_, cf_.assign(network='Whole-TNTome network')], ignore_index=True)[['network', 'community', 'size', 'pct_highly_disordered', 'n_drivers', 'n_driver_hubs', 'top_localization', 'enriched_GO_terms', 'members']]
assert len(s17) == 11 and s17.groupby('network')['size'].sum().to_dict() == {'LLPS-driver network': 207, 'Whole-TNTome network': 1160} and s17.groupby('network').n_driver_hubs.sum().tolist() == [21, 21]
S17_DEF = {'network': 'LLPS-driver network (largest connected component, 207 proteins) or network of the whole TNTome (1,160 connected proteins)', 'community': 'Community (Table S2 of the Supplementary Materials)',
           'size': 'Number of proteins', 'pct_highly_disordered': 'Share of proteins with PPIDR >= 50%, in percent (100 in the driver network by construction)',
           'n_drivers': 'Number of highly disordered predicted LLPS drivers', 'n_driver_hubs': 'Number of the 21 hubs of the driver network', 'top_localization': 'Most frequent curated location (Localization_primary); tied locations are all listed',
           'enriched_GO_terms': 'The four most over-represented GO terms of the source annotation relative to all proteins of the same network: term (proteins of the community with the term/size of the community, Benjamini-Hochberg FDR of a one-sided Fisher test)',
           'members': 'Gene names of the proteins of the community'}
s18 = rd(RES / 'network_tnt_regulators_v12_0.tsv')[['Gene', 'UniProt_ID', 'PPIDR', 'disorder_class', 'vesicle_comparison', 'community', 'degree', 'neighbours_highly_disordered', 'neighbours_predicted_drivers', 'neighbours_driver_hubs', 'driver_neighbours']]
assert len(s18) == 22 and set(['CD9', 'CD81', 'CD63', 'CD151']) <= set(s18.Gene)
S18_DEF = {'Gene': 'Gene name of a tetraspanin, integrin or other protein implicated in TNT formation that is present in the TNTome', 'UniProt_ID': 'UniProt accession', 'PPIDR': 'PPIDR_MDP as in sheet S1_TNTome_proteins',
           'disorder_class': 'Disorder class', 'vesicle_comparison': 'Vesicle_comparison as in sheet S1_TNTome_proteins', 'community': 'Community of the whole-TNTome network', 'degree': 'Number of partners in the whole-TNTome network',
           'neighbours_highly_disordered': 'Partners that are highly disordered', 'neighbours_predicted_drivers': 'Partners that are highly disordered predicted LLPS drivers',
           'neighbours_driver_hubs': 'Partners that are hubs of the driver network', 'driver_neighbours': 'Gene names of the partners that are highly disordered predicted LLPS drivers'}
s19 = rd(RES / 'tntome_membership_table.tsv')
assert len(s19) == 30 and s19.grouping.value_counts().to_dict() == {'Cellular location': 11, 'Whole-cell abundance stratum': 10, 'RNA-binding proteins and translation machinery (UniProt keywords)': 9}
assert int(s19[s19.grouping == 'Whole-cell abundance stratum'].n_TNTome.sum()) == 1079 and int(s19[s19.grouping == 'Whole-cell abundance stratum'].n_control.sum()) == 6182
assert int(s19[(s19.grouping == 'Cellular location') & ~s19.group.str.startswith('Any nuclear')].n_TNTome.sum()) == 1079
assert int(s19[s19.group == 'RNA-binding (keyword)'].n_control.iloc[0]) == int(s11.RNA_binding_UniProt_keyword.sum())
S19_DEF = {'grouping': 'Whole-cell abundance stratum, cellular location, or RNA-binding proteins and translation machinery defined by UniProt keywords',
           'group': 'Group of U2OS proteins; all rows refer to the 7,261 proteins with whole-cell copy numbers (1,079 of the TNTome and the 6,182 control proteins)',
           'n_TNTome': 'Proteins of the group that belong to the TNTome', 'n_control': 'Proteins of the group that belong to the control (sheet S11_U2OS_control)',
           'pct_of_group_in_TNTome': 'Percentage of the proteins of the group that belong to the TNTome', 'pct_of_TNTome': 'Proteins of the group as a percentage of the 1,079 TNTome proteins',
           'pct_of_control': 'Proteins of the group as a percentage of the 6,182 control proteins',
           'odds_ratio': 'Odds that a protein of the group belongs to the TNTome, relative to all other proteins (above 1: over-represented in the TNTome)', 'p': "Fisher's exact test",
           'odds_ratio_equal_abundance': 'Cochran-Mantel-Haenszel odds ratio across the ten strata of whole-cell abundance', 'p_equal_abundance': 'Cochran-Mantel-Haenszel test',
           'adjusted_p_equal_abundance': 'Benjamini-Hochberg adjustment across the nine locations with at least 10 TNTome proteins'}
# ------------------------------------------------------------------ S21: disorder classes against CH-CDF quadrants
s21 = rd(RES / 'concordance_class_by_quadrant_table.tsv')
s21['Disorder_class'] = s21.Disorder_class.str.capitalize()
assert len(s21) == 5 and int(s21.Total.iloc[-1]) == 1176 == int(s21.Total.iloc[:4].sum()) and list(s21.iloc[-1, 1:5].astype(int)) == [651, 253, 241, 31]
assert (s1.groupby('CH_CDF_Quadrant').size().reindex(['Q1_Ordered', 'Q2_Mixed', 'Q3_Disordered', 'Q4_Unusual']).values == s21.iloc[-1, 1:5].astype(int).values).all()
S21_DEF = {'Disorder_class': 'Disorder class by PPIDR_MDP (Table 1 of the manuscript); the last row is the whole TNTome',
           'Q1_ordered_by_both': 'Number of proteins in quadrant Q1 of the CH-CDF analysis (dCDF >= 0 and dCH <= 0)', 'Q2_mixed': 'Number in Q2 (dCDF < 0 and dCH <= 0)',
           'Q3_disordered_by_both': 'Number in Q3 (dCDF < 0 and dCH > 0)', 'Q4_unusual': 'Number in Q4 (dCDF >= 0 and dCH > 0)', 'Total': 'Number of proteins of the class',
           'pct_Q1_ordered_by_both': 'Percentage of the class in Q1', 'pct_Q2_mixed': 'Percentage of the class in Q2', 'pct_Q3_disordered_by_both': 'Percentage of the class in Q3',
           'pct_Q4_unusual': 'Percentage of the class in Q4'}
SHEETS = [
    ('S1_TNTome_proteins', s1, S1_DEF, 'All 1,177 TNTome proteins with every score used in the manuscript'),
    ('S2_Disorder_extremes', s2, S2_DEF, 'The 16 most disordered (PPIDR > 97%) and the 17 most ordered (PPIDR < 0.5%) proteins (Table 4)'),
    ('S3_ELM_instances', s3, S3_DEF, 'ELM motif instances in the 16 most disordered proteins, as returned by the ELM server (Table 7)'),
    ('S4_ELM_summary', s4, S4_DEF, 'Motif counts, density, overlap and shuffled-sequence control for the same 16 proteins (Table S1)'),
    ('S5_Network_proteins', s5, S5_DEF, 'Proteins of the STRING network of the 220 highly disordered predicted LLPS drivers, with degree, hub status and community (Table 8)'),
    ('S6_Network_edges', s6, S6_DEF, 'Edges of that network with the STRING evidence channels (STRING v12.0)'),
    ('S7_Enrichment_genome', s7, E_DEF, 'Functional enrichment of the 220 proteins against the human genome (complete STRING output; Table 9)'),
    ('S8_Enrichment_TNTome', s8, E_DEF, 'Functional enrichment of the 220 proteins against the mapped TNTome proteins as background (complete STRING output; Table S3)'),
    ('S9_Compartments', s9, S9_DEF, 'The 2 x 2 tables behind the compartment comparisons (Section 3.7)'),
    ('S10_Network_thresholds', s10, S10_DEF, 'The driver network at stricter confidence thresholds and by evidence channel'),
    ('S11_U2OS_control', s11, S11_DEF, 'Control: U2OS proteins outside the TNTome, with disorder predictions and, for a stratified sample, FuzDrop scores'),
    ('S12_Membrane_reference', s12, S12_DEF, 'Membrane-protein reference set with disorder predictions, expression in U2OS and membrane annotation'),
    ('S13_Location_and_role', s13, S13_DEF, 'Disorder, predicted phase separation and network hubs of the TNTome by cellular location and by role class'),
    ('S14_Location_vs_control', s14, S14_DEF, 'TNTome against the U2OS control within each cellular location'),
    ('S15_TNTome_network_proteins', s15, S15_DEF, 'Proteins of the STRING network of the whole TNTome, with degree and community (Figure S6)'),
    ('S16_TNTome_network_edges', s16, S6_DEF, 'Edges of the network of the whole TNTome with the STRING evidence channels (STRING v12.0)'),
    ('S17_Network_communities', s17, S17_DEF, 'Communities of the driver network and of the whole-TNTome network (Table S2)'),
    ('S18_TNT_regulators', s18, S18_DEF, 'Tetraspanins, integrins and other TNT-related proteins in the whole-TNTome network, with their links to predicted drivers and hubs'),
    ('S19_TNTome_membership', s19, S19_DEF, 'Which U2OS proteins are found in the TNTome: by whole-cell abundance, by cellular location and for RNA-binding proteins, against the U2OS control'),
    ('S20_Membrane_set_subsets', s20, S20_DEF, 'Disorder classes of the TNTome against the membrane reference set and its subsets (expressed in U2OS, predicted membrane proteins, plasma-membrane location)'),
    ('S21_Class_by_quadrant', s21, S21_DEF, 'The four disorder classes against the four quadrants of the CH-CDF analysis (Table 3)'),
]
for name, df, defs, _ in SHEETS:
    assert len(name) <= 31 and list(defs) == list(df.columns), (name, [c for c in df.columns if c not in defs], [c for c in defs if c not in df.columns])
    assert max(df[c].map(lambda v: len(str(v))).max() for c in df.columns) < 32000, name          # limit of an Excel cell is 32,767 characters

readme = [['Supplementary Data 1', ''],
          ['Connecting the Drops: Computational Dissection of Intrinsic Disorder and Phase-Separation Propensity in the U2OS Tunneling Nanotube Proteome', ''],
          ['', ''],
          ['Sources', ''],
          ['TNTome protein list, abundances and GO annotations', 'Notario Manzano et al., eLife 2024, 13, doi:10.7554/eLife.99172 (Supplementary files 1, 5 and 6)'],
          ['U2OS whole-cell protein copy numbers', 'Beck et al., Mol Syst Biol 2011, 7, 549, doi:10.1038/msb.2011.82'],
          ['Membrane reference set and U2OS RNA expression', 'Human Protein Atlas (https://www.proteinatlas.org), licensed under CC BY-SA 4.0'],
          ['Protein names, subcellular locations and review status', 'UniProt (https://www.uniprot.org)'],
          ['Disorder, phase-separation, motif and network predictions', 'RIDAO, FuzDrop, D2P2, ELM and STRING v12.0, as described in the Methods'],
          ['Empty cells', 'The value does not exist for that protein (not scored, not quantified or not in the analysis concerned)'],
          ['', ''],
          ['Sheet', 'Content (rows)']]
readme += [[name, f'{desc} ({len(df):,} rows)'] for name, df, _, desc in SHEETS]
readme += [['', ''], ['Column definitions', '']]
for name, df, defs, _ in SHEETS:
    readme += [['', ''], [name, '']] + [[c, d] for c, d in defs.items()]
readme = pd.DataFrame(readme)

xlsx = OUT / 'Supplementary_Data_1.xlsx'
with pd.ExcelWriter(xlsx, engine='openpyxl') as w:
    readme.to_excel(w, sheet_name='README', index=False, header=False)
    for name, df, _, _ in SHEETS:
        df.to_excel(w, sheet_name=name, index=False)
        df.to_csv(OUT / 'tsv' / f'{name}.tsv', sep='\t', index=False)
    from openpyxl.styles import Font, Alignment
    from openpyxl.utils import get_column_letter
    ws = w.sheets['README']
    ws.column_dimensions['A'].width, ws.column_dimensions['B'].width = 38, 150
    heads = {'Supplementary Data 1', 'Sources', 'Sheet', 'Column definitions'} | {s[0] for s in SHEETS}
    for row in ws.iter_rows():
        if row[0].value in heads and not (row[1].value and row[0].value in {s[0] for s in SHEETS}):
            row[0].font = Font(bold=True)
            if row[0].value == 'Sheet':
                row[1].font = Font(bold=True)
        row[1].alignment = Alignment(wrap_text=True, vertical='top')
        row[0].alignment = Alignment(vertical='top')
    ws['A1'].font = Font(bold=True, size=14)
    for name, df, _, _ in SHEETS:
        ws = w.sheets[name]
        ws.freeze_panes = 'A2'
        ws.auto_filter.ref = ws.dimensions
        for j, c in enumerate(df.columns, 1):
            ws.cell(row=1, column=j).font = Font(bold=True)
            longest = df[c].map(lambda v: 0 if pd.isna(v) else len(str(v))).quantile(0.9) if len(df) else 0
            ws.column_dimensions[get_column_letter(j)].width = float(min(max(len(str(c)) + 2, longest + 2, 8), 45))
print('wrote', xlsx, f'({xlsx.stat().st_size / 1e6:.1f} MB)')
for name, df, _, _ in SHEETS:
    print(f'   {name:24s} {len(df):6,d} rows x {df.shape[1]:2d} columns')
