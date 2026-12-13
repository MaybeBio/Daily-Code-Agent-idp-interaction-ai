import pytest

torch = pytest.importorskip("torch")
pytest.importorskip("torchvision")

from encoder_v3_multi_task_mcc.CustomModel import make_model3  # noqa: E402


def test_encoder_activation_is_parameter_free_and_switchable():
    with_relu = make_model3(["ss", "disorder"], d_model=8, hidden_layer=[6, 4], dropout=0.0)
    without_relu = make_model3(
        ["ss", "disorder"], d_model=8, hidden_layer=[6, 4], dropout=0.0, encoder_activation=False
    )
    # Same parameters, so legacy checkpoints load strictly into either variant.
    without_relu.load_state_dict(with_relu.state_dict(), strict=True)
    with_relu.eval()
    without_relu.eval()

    features = torch.randn(5, 8)
    encoded = with_relu.encoder(features)
    assert torch.equal(with_relu.encoder_activation(encoded), encoded.clamp(min=0))
    assert torch.equal(without_relu.encoder_activation(encoded), encoded)
