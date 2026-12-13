import pytest

from esm_mppnet.cli import main


def test_cli_help_without_arguments(capsys):
    main([])
    assert "predict" in capsys.readouterr().out


def test_unknown_command_is_rejected():
    with pytest.raises(SystemExit):
        main(["not-a-command"])


def test_analysis_commands_are_registered():
    from esm_mppnet.cli import COMMANDS

    assert COMMANDS["analyze-global-disjoint"] == "cv_experiment.analyze_global_metrics_new"
    assert COMMANDS["plot-disorder-density"] == "cv_experiment.order_disorder_density"
