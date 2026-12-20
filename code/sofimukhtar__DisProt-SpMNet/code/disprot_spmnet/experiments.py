"""Model and ablation definitions.

Each entry overrides the defaults of MultiTaskNet / the loss / the input features.
"""

MAIN_MODELS = {
    "CNN-BiLSTM": dict(features="onehot_phys"),
    "ProteinLM*": dict(arch="only_fc"),
    "ProteinLM": dict(),
    "ProteinLM-wide": dict(hidden=336, lstm_hidden=336),
    "ProteinLM+SE": dict(block="se"),
    "ProteinLM+SpM (no gate)": dict(block="spm_nogate"),
    "DisProt-SpMNet": dict(block="spm"),
}

SPM_ABLATIONS = {
    "SpM w/o channel screening": dict(block="spm_no_channel"),
    "SpM w/o local screening": dict(block="spm_no_local"),
    "SpM w/o inspection": dict(block="spm_no_inspection"),
    "SpM w/o std in channel stats": dict(block="spm_no_std"),
    "SpM w/o uncertainty weighting": dict(block="spm_no_uncertainty_weighting"),
    "SpM fixed alpha = 1": dict(block="spm_fixed_alpha_1"),
    "SpM fixed alpha = 0.1": dict(block="spm_fixed_alpha_0.1"),
    "SpM at position A only": dict(block="spm", block_positions=("A",)),
    "SpM at position B only": dict(block="spm", block_positions=("B",)),
}

ARCH_ABLATIONS = {
    "FC only": dict(arch="only_fc", block="spm"),
    "FC + CNN": dict(arch="fc_cnn", block="spm"),
    "FC + BiLSTM": dict(arch="fc_bilstm", block="spm"),
}

FEATURE_ABLATIONS = {
    "one-hot": dict(features="onehot", block="spm"),
    "physicochemical": dict(features="phys", block="spm"),
    "one-hot + phys": dict(features="onehot_phys", block="spm"),
    "ProtT5 + one-hot": dict(features="prott5_onehot", block="spm"),
    "ProtT5 + phys": dict(features="prott5_phys", block="spm"),
    "ProtT5 + one-hot + phys": dict(features="prott5_onehot_phys", block="spm"),
}

TASK_ABLATIONS = {
    "SS8 only": dict(block="spm", tasks=("ss8",), loss_weights={"ss8": 1.0}),
    "SS8 + RSA": dict(block="spm", tasks=("ss8", "rsa"), loss_weights={"ss8": 1.0, "rsa": 20.0}),
    "SS8 + phi/psi": dict(block="spm", tasks=("ss8", "phi", "psi"),
                          loss_weights={"ss8": 1.0, "phi": 10.0, "psi": 5.0}),
    "equal loss weights": dict(block="spm", loss_weights={"ss8": 1.0, "rsa": 1.0, "phi": 1.0, "psi": 1.0}),
}

GROUPS = {
    "main": MAIN_MODELS,
    "spm": SPM_ABLATIONS,
    "architecture": ARCH_ABLATIONS,
    "features": FEATURE_ABLATIONS,
    "tasks": TASK_ABLATIONS,
}


def all_experiments():
    out = {}
    for g in GROUPS.values():
        out.update(g)
    return out


def slug(name):
    keep = "".join(c if c.isalnum() else "_" for c in name)
    return "_".join(p for p in keep.split("_") if p)
