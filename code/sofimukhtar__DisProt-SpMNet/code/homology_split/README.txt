Homology-separated splits of IDR2505 (1,236 proteins, 2,505 regions, 2,534 windows)

Method
  1. Full UniProt sequences of all 1,236 proteins (idr_seqs.fasta; 7 retired entries replaced as described).
  2. All-against-all global alignment of the 1,233 proteins >= 30 residues: Needleman-Wunsch, BLOSUM62,
     gap open -10, gap extend -0.5 (Biopython PairwiseAligner); 759,528 pairs (all_pairs_identity.tsv.gz).
       identity = identical aligned pairs / alignment columns between the first and last aligned residue
       coverage = aligned residues / length of the shorter sequence
  3. Two proteins are linked if identity >= T and coverage >= 0.80. Clusters = connected components
     (single linkage), so no protein has a >= T partner outside its cluster. The 3 proteins < 30 aa
     (P56917, P57104, Q8IVG9) are singletons.
  4. Clusters assigned to train/val/test 70:15:15 of the windows (UniProt-grouped procedure applied to
     clusters; seed 42). All regions, windows and isoforms of a protein, and all members of a cluster,
     are in one set.

Files
  cluster_split_25pct.tsv, cluster_split_30pct.tsv     protein -> cluster -> set
  split_counts_*.tsv                                   clusters/proteins/regions/windows/residues per set
  identity_audit_protein_*.tsv                         maximum cross-split identity (by construction < T)
  identity_audit_region_25pct.txt                      region-level audit with shuffled background
  manifests/S1..S5                                     S1 accession manifest (accession, 25% and 30% splits),
                                                       S2 windows, S3 cluster membership (25% and 30%),
                                                       S4 PDB/chain mapping, S5 coverage and masks
  all_pairs_identity.tsv.gz                            identity and coverage of every protein pair
