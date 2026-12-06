# =============================================================================
# UPDATED TOOL_THRESHOLDS for pred_consensus.py
# =============================================================================
# Replace the TOOL_THRESHOLDS dict in scripts/pred_consensus.py with this.
#
# Changes from v1:
# - crossbeta_predictor: threshold 0.54 (per Gonay et al. default)
# - path_tool: threshold 0.5 (binary classification output)
# - foldamyloid: threshold 21.4 (per Garbuzynskiy et al.; this is the
#   hybrid scale value above which a residue is predicted amyloidogenic)
# - Removed duplicate "crossbeta_predictor" entry that had wrong threshold

TOOL_THRESHOLDS = {
    # Local tools
    "crossbeta_predictor": 0.54,   # Gonay et al. default; per-residue score
    "path_tool":           0.5,    # Binary classification from RF
    "archcandy":           0.5,    # Probability of cross-beta arc
    "appnn":               0.5,    # APPNN aggregation probability
    # Remote tools
    "foldamyloid":         21.4,   # Hybrid scale score (Garbuzynskiy et al.)
    "waltz":               0.0,    # Binary: above 0 = predicted amyloidogenic
    "pasta2":             -5.0,    # Energy: more negative = more amyloidogenic
    "aggrescan":           0.0,    # a3v: positive = aggregation-prone
    "metamyl":             0.5,    # Probability
    "amypred_frl":         0.5,    # Probability
}

# Direction: tools where LOWER score = MORE amyloidogenic
LOWER_IS_AMYLOID = {"pasta2"}

# NOTE on FoldAmyloid threshold:
# FoldAmyloid's hybrid scale outputs values typically in the range 15-30.
# The original paper (Garbuzynskiy et al., Bioinf. 2010) uses 21.4 as the
# optimal threshold from ROC analysis. Positions with score > 21.4 are
# classified as amyloidogenic. This is qualitatively different from the
# 0-1 probability range used by most other tools — the z-score normalization
# step in the consensus pipeline handles this discrepancy by converting
# all tools to a common scale before cross-protein comparison.
