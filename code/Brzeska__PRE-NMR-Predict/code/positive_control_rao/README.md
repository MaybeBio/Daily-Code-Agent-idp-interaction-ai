# Positive control: Rao et al. 2020 contact prediction through the PRE pipeline

Same features (scripts/esm_features.py, regression.build_features) and the same fitting code
(regression.fit / predict / pooled_wmse, inner leave-one-protein-out lambda choice), with the
target swapped from ln<r^-6> to "Cb-Cb < 8 A contact" (0/1), on 302 PDB crystal structures
(20 train, 20 validation, 262 test; split.json).

Rerun, in this folder:
  ./fetch_structures.sh                 # mmCIF downloads (~44 MB)
  python parse_structures.py            # -> structures.json
  python make_split_and_features.py     # -> split.json, featroot/ (~2 GB, runs esm_features.main unchanged)
  python check_features.py              # saved features x ESM's own contact-head weights == model.predict_contacts
  python synth_test.py                  # regression.fit recovers planted coefficients; = explicit dummy OLS
  python fit_pipeline.py                # the PRE pipeline's fit on contacts -> models/pipeline_*.npz
  python fit_rao.py                     # Rao: L1 logistic regression -> models/rao_*.npz, esm_shipped_head.npz
  python evaluate.py val ; python evaluate.py test   # -> precision_val.csv, precision_test.csv

Result (262 test proteins, top-L long-range precision, |i-j| >= 24):
  ESM-2 shipped contact head     52.0
  Rao recipe refit here (C=0.003) 52.3
  PRE pipeline, lasso / ridge    53.1 / 52.9
  For reference, ESM GitHub README ("Large valid" set, a different test set): "ESM-2 (700M)" 50.1
  (presumably this 650M model; the README does not say), ESM-1b (Rao 2020's model) 41.1.
  The paper itself could not be fetched (bioRxiv 403), so its exact protocol is not checked line by line.
