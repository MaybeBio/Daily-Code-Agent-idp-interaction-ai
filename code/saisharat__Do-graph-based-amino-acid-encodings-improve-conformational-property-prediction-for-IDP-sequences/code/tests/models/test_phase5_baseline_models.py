from pathlib import Path
import sys

import torch


ROOT = Path(__file__).resolve().parents[2]

if str(ROOT) not in sys.path:
    sys.path.insert(
        0,
        str(ROOT),
    )


from src.models.phase5_baseline_models import (
    FixedVectorMLPBaseline,
    OrdinalEmbeddingCNNBaseline,
    ResidueMLPPoolBaseline,
    SequenceCNNBaseline,
    TemperatureConditionedMultiTaskHead,
    validate_multitask_output,
)


SEED = 20260709


def assert_close(
    a,
    b,
    *,
    atol=1e-6,
    rtol=1e-6,
    message="tensor mismatch",
):

    if not torch.allclose(
        a,
        b,
        atol=atol,
        rtol=rtol,
    ):
        raise AssertionError(
            message
        )


def check_gradients(model):

    grads = [
        p.grad
        for p in model.parameters()
        if (
            p.requires_grad
            and
            p.grad is not None
        )
    ]

    if not grads:
        raise AssertionError(
            "No model parameter received a gradient."
        )

    if not all(
        torch.isfinite(
            g
        ).all().item()
        for g
        in grads
    ):
        raise AssertionError(
            "A model gradient is non-finite."
        )


def run():

    # ----------------------------------------------------------------------
    # IMPORTANT:
    #
    # Numerical widths below are TEST FIXTURES ONLY.
    # They are NOT production hyperparameters and are not persisted as such.
    # ----------------------------------------------------------------------

    torch.manual_seed(
        SEED
    )

    torch.use_deterministic_algorithms(
        True
    )


    # ======================================================================
    # T01 — Temperature fusion is structurally explicit.
    # ======================================================================

    head = TemperatureConditionedMultiTaskHead(
        latent_dim=4,
        head_hidden_dim=7,
        dropout=0.0,
    )

    head.eval()

    latent = torch.tensor(
        [
            [1.0, 2.0, 3.0, 4.0],
            [1.0, 2.0, 3.0, 4.0],
        ],
        dtype=torch.float32,
    )

    temp = torch.tensor(
        [
            [-1.5],
            [1.5],
        ],
        dtype=torch.float32,
    )

    fused = head.fuse_inputs(
        latent,
        temp,
    )

    if tuple(
        fused.shape
    ) != (2, 5):

        raise AssertionError(
            "T01 fused-input shape failed."
        )

    assert_close(
        fused[
            0,
            :-1,
        ],
        fused[
            1,
            :-1,
        ],
        message=(
            "T01 sequence latent changed "
            "between temperatures."
        ),
    )

    if float(
        fused[
            0,
            -1,
        ]
    ) == float(
        fused[
            1,
            -1,
        ]
    ):

        raise AssertionError(
            "T01 temperature condition is absent."
        )

    print(
        "[PASS] T01 explicit temperature-conditioning fusion"
    )


    # ======================================================================
    # T02 — Fixed-vector MLP baseline.
    # ======================================================================

    model = FixedVectorMLPBaseline(
        feature_dim=20,
        hidden_dims=[13, 9],
        head_hidden_dim=7,
        dropout=0.0,
    )

    x = torch.randn(
        4,
        20,
    )

    t = torch.tensor(
        [
            [-1.5],
            [-0.5],
            [0.5],
            [1.5],
        ],
        dtype=torch.float32,
    )

    out = model(
        x,
        t,
    )

    validate_multitask_output(
        out,
        batch_size=4,
    )

    print(
        "[PASS] T02 fixed-vector MLP forward contract"
    )


    # ======================================================================
    # T03 — Sequence CNN output contract.
    # ======================================================================

    cnn = SequenceCNNBaseline(
        input_dim=20,
        conv_channels=[12, 9],
        kernel_sizes=[3, 5],
        head_hidden_dim=7,
        dropout=0.0,
    )

    x = torch.randn(
        3,
        11,
        20,
    )

    lengths = [
        11,
        7,
        4,
    ]

    mask = torch.zeros(
        3,
        11,
        dtype=torch.bool,
    )

    for i, length in enumerate(
        lengths
    ):
        mask[
            i,
            :length,
        ] = True

    # Deliberately contaminate padded source values.
    # The model must explicitly remove them before convolution.
    x[
        ~mask
    ] = 999.0

    t = torch.tensor(
        [
            [-1.0],
            [0.0],
            [1.0],
        ],
        dtype=torch.float32,
    )

    out = cnn(
        x,
        mask,
        t,
    )

    validate_multitask_output(
        out,
        batch_size=3,
    )

    print(
        "[PASS] T03 residue-sequence CNN forward contract"
    )


    # ======================================================================
    # T04 — CNN right-padding invariance.
    # ======================================================================

    cnn.eval()

    valid = torch.randn(
        1,
        5,
        20,
    )

    x8 = torch.zeros(
        1,
        8,
        20,
    )

    x12 = torch.zeros(
        1,
        12,
        20,
    )

    x8[
        :,
        :5,
        :,
    ] = valid

    x12[
        :,
        :5,
        :,
    ] = valid

    mask8 = torch.zeros(
        1,
        8,
        dtype=torch.bool,
    )

    mask12 = torch.zeros(
        1,
        12,
        dtype=torch.bool,
    )

    mask8[
        :,
        :5,
    ] = True

    mask12[
        :,
        :5,
    ] = True

    z8 = cnn.encode(
        x8,
        mask8,
    )

    z12 = cnn.encode(
        x12,
        mask12,
    )

    assert_close(
        z8,
        z12,
        atol=1e-6,
        rtol=1e-6,
        message=(
            "T04 CNN latent depends on "
            "amount of right padding."
        ),
    )

    print(
        "[PASS] T04 CNN right-padding invariance"
    )


    # ======================================================================
    # T05 — ORDINAL20 categorical contract.
    # ======================================================================

    ordinal = OrdinalEmbeddingCNNBaseline(
        embedding_dim=6,
        conv_channels=[10, 8],
        kernel_sizes=[3, 3],
        head_hidden_dim=7,
        dropout=0.0,
    )

    ids = torch.tensor(
        [
            [1, 2, 3, 4, 5, 0, 0],
            [20, 19, 18, 17, 16, 15, 14],
        ],
        dtype=torch.long,
    )

    mask = torch.tensor(
        [
            [True, True, True, True, True, False, False],
            [True, True, True, True, True, True, True],
        ],
        dtype=torch.bool,
    )

    t = torch.tensor(
        [
            [-0.5],
            [0.5],
        ],
        dtype=torch.float32,
    )

    out = ordinal(
        ids,
        mask,
        t,
    )

    validate_multitask_output(
        out,
        batch_size=2,
    )

    padding_row = ordinal.embedding.weight[
        0
    ].detach()

    assert_close(
        padding_row,
        torch.zeros_like(
            padding_row
        ),
        message=(
            "T05 embedding padding row "
            "is not zero."
        ),
    )

    print(
        "[PASS] T05 ORDINAL20 categorical embedding contract"
    )


    # Expected failure: categorical ID 0 in a valid residue position.
    bad_ids = ids.clone()

    bad_ids[
        0,
        0,
    ] = 0

    try:

        ordinal.encode(
            bad_ids,
            mask,
        )

    except ValueError:
        pass

    else:

        raise AssertionError(
            "T05 expected ORDINAL20 failure was not raised."
        )

    print(
        "[PASS] T05b ORDINAL20 invalid-valid-ID guard"
    )


    # ======================================================================
    # T06 — Frozen-random residue MLP + masked pooling.
    # ======================================================================

    rfe = ResidueMLPPoolBaseline(
        input_dim=5,
        residue_hidden_dims=[11, 7],
        head_hidden_dim=6,
        dropout=0.0,
    )

    x = torch.randn(
        3,
        9,
        5,
    )

    mask = torch.tensor(
        [
            [True] * 9,
            [True] * 6 + [False] * 3,
            [True] * 3 + [False] * 6,
        ],
        dtype=torch.bool,
    )

    x[
        ~mask
    ] = -777.0

    t = torch.tensor(
        [
            [-1.0],
            [0.0],
            [1.0],
        ],
        dtype=torch.float32,
    )

    out = rfe(
        x,
        mask,
        t,
    )

    validate_multitask_output(
        out,
        batch_size=3,
    )

    print(
        "[PASS] T06 RFE shared-MLP masked-pooling contract"
    )


    # ======================================================================
    # T07 — RFE right-padding invariance.
    # ======================================================================

    rfe.eval()

    valid = torch.randn(
        1,
        4,
        5,
    )

    x6 = torch.zeros(
        1,
        6,
        5,
    )

    x10 = torch.zeros(
        1,
        10,
        5,
    )

    x6[
        :,
        :4,
    ] = valid

    x10[
        :,
        :4,
    ] = valid

    m6 = torch.tensor(
        [[True] * 4 + [False] * 2],
        dtype=torch.bool,
    )

    m10 = torch.tensor(
        [[True] * 4 + [False] * 6],
        dtype=torch.bool,
    )

    z6 = rfe.encode(
        x6,
        m6,
    )

    z10 = rfe.encode(
        x10,
        m10,
    )

    assert_close(
        z6,
        z10,
        message=(
            "T07 RFE latent depends on "
            "amount of right padding."
        ),
    )

    print(
        "[PASS] T07 RFE right-padding invariance"
    )


    # ======================================================================
    # T08 — Differentiability smoke test.
    #
    # This is NOT model training:
    #   - no optimizer
    #   - no parameter update
    #   - one synthetic backward graph only
    # ======================================================================

    model = FixedVectorMLPBaseline(
        feature_dim=20,
        hidden_dims=[9],
        head_hidden_dim=7,
        dropout=0.0,
    )

    model.train()

    x = torch.randn(
        5,
        20,
    )

    t = torch.randn(
        5,
        1,
    )

    out = model(
        x,
        t,
    )

    loss = (
        out[
            "rg_z"
        ].square().mean()
        +
        out[
            "nu_z"
        ].square().mean()
        +
        out[
            "regime_logits"
        ].square().mean()
    )

    loss.backward()

    check_gradients(
        model
    )

    print(
        "[PASS] T08 differentiability/backward smoke test "
        "(no optimizer step)"
    )


    # ======================================================================
    # T09 — Deterministic reinitialization under frozen seed.
    # ======================================================================

    torch.manual_seed(
        SEED
    )

    a = FixedVectorMLPBaseline(
        feature_dim=20,
        hidden_dims=[9],
        head_hidden_dim=7,
        dropout=0.0,
    )

    params_a = [
        p.detach().clone()
        for p
        in a.parameters()
    ]

    torch.manual_seed(
        SEED
    )

    b = FixedVectorMLPBaseline(
        feature_dim=20,
        hidden_dims=[9],
        head_hidden_dim=7,
        dropout=0.0,
    )

    params_b = [
        p.detach().clone()
        for p
        in b.parameters()
    ]

    if len(
        params_a
    ) != len(
        params_b
    ):

        raise AssertionError(
            "T09 parameter-list length mismatch."
        )

    for pa, pb in zip(
        params_a,
        params_b,
    ):

        assert_close(
            pa,
            pb,
            atol=0.0,
            rtol=0.0,
            message=(
                "T09 deterministic initialization failed."
            ),
        )

    print(
        "[PASS] T09 frozen-seed deterministic initialization"
    )


    print(
        "[PASS] ALL PHASE-5 BASELINE MODEL ARCHITECTURE TESTS PASSED"
    )


if __name__ == "__main__":

    run()
