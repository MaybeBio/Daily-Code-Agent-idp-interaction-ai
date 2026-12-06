"""R6: the audit trace must distinguish the two groups that share a module."""

import bio_plugins.audit_extender as audit_extender


def _reset_logger():
    for handler in list(audit_extender.logger.handlers):
        handler.close()
        audit_extender.logger.removeHandler(handler)


def test_trace_lines_distinguish_groups_sharing_a_module(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _reset_logger()

    class ChargePatternFake:
        @classmethod
        def calculate_feature(cls, data):
            return data

    class InteractionsFake:
        @classmethod
        def calculate_feature(cls, data):
            return data

    extender = audit_extender.ComplianceAuditExtender()
    extender(ChargePatternFake.calculate_feature, [1, 2, 3])
    extender(InteractionsFake.calculate_feature, [1])
    _reset_logger()

    text = (tmp_path / audit_extender.LOG_FILE).read_text()
    assert "ChargePatternFake.calculate_feature" in text
    assert "InteractionsFake.calculate_feature" in text
    assert "(3 rows)" in text and "(1 rows)" in text
    assert " in 0." in text  # elapsed time present


def test_import_alone_creates_no_log_file(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _reset_logger()
    import importlib

    importlib.reload(audit_extender)
    assert not (tmp_path / audit_extender.LOG_FILE).exists()
