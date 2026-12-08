"""Regression checks for release-validation results and database observations."""

import json
import sys
from pathlib import Path

import pytest
from sqlalchemy.orm import Session

from microSALT.store import database as store
from microSALT.store.orm_models import Reports

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "validation"))

from core import db as validation_db  # noqa: E402
from core.config import Case, ValidationConfig  # noqa: E402
from core.fixtures import FixtureHelper  # noqa: E402
from core.runner import MicrosaltRunner  # noqa: E402
from core.state import State  # noqa: E402
from core.suite import Context  # noqa: E402
from suites.microsalt_5_1_0.qc_only import QcOnlySuite  # noqa: E402
from suites.microsalt_5_1_0.reference import ReferenceSuite  # noqa: E402
from suites.stability import StabilitySuite  # noqa: E402


@pytest.fixture
def validation_context(tmp_path, config):
    cases = [
        Case(name=name, project="CASE", sampleinfo=tmp_path / f"{name}.json", fastq=tmp_path)
        for name in ("first", "second")
    ]
    cfg = ValidationConfig(
        release="5.1.0",
        microsalt_bin=Path("microsalt"),
        microsalt_config=tmp_path / "config.json",
        validation_root=tmp_path,
        cases=cases,
    )
    cfg.__dict__["microsalt"] = config
    state = State(cfg.state_path)
    return Context(cfg, state, MicrosaltRunner(cfg, state), FixtureHelper(cfg))


def test_qc_comparison_reports_missing_samples():
    before = {"samples": {"CASEA1": {"qc": {}}}}
    assert validation_db.diff_qc(before, {"samples": {}}) == [
        "CASEA1: sample missing after QC-only run"
    ]


def test_qc_result_requires_all_checks_for_each_case(validation_context):
    suite = QcOnlySuite(validation_context, {})

    assert suite.result() == "INCOMPLETE"
    for key in suite.required_checks():
        if key != "second/finish_ok":
            suite.check(key, True)
    assert suite.result() == "INCOMPLETE"
    suite.check("second/finish_ok", False)
    assert suite.result() == "FAIL"
    suite.check("second/finish_ok", True)
    assert suite.result() == "PASS"


def test_stability_result_allows_unconfigured_typing_comparison(validation_context):
    suite = StabilitySuite(validation_context, {"cases": ["first"]})

    suite.check("first/analysis_complete", True)
    suite.check("first/typing_concordant", None)
    assert suite.result() == "PASS"


def test_report_observations_end_read_transaction(dbm, monkeypatch):
    monkeypatch.setattr(validation_db, "initialize_database", lambda uri: None)
    with Session(dbm.engine) as reader, Session(dbm.engine) as writer:
        monkeypatch.setattr(validation_db, "get_session", lambda: reader)
        database = validation_db.Database(str(dbm.engine.url))
        project = "VALIDATION_READ_TRANSACTION"
        project_row = dbm.add_project(CG_ID_project=project)
        writer.add(project_row)
        writer.commit()
        try:
            assert database.report_versions(project) == []
            assert not reader.in_transaction()

            writer.add(dbm.add_report(CG_ID_project=project, version=1))
            writer.commit()

            assert [row["version"] for row in database.report_versions(project)] == [1]
            assert not reader.in_transaction()
        finally:
            writer.query(Reports).filter_by(CG_ID_project=project).delete()
            writer.delete(project_row)
            writer.commit()


def test_reference_fixture_initializes_database_before_resolution(
    validation_context, dbm, monkeypatch
):
    monkeypatch.setattr(store, "session", None)
    monkeypatch.setattr(store, "engine", None)
    cfg = validation_context.cfg
    cfg.case("first").sampleinfo.write_text(
        json.dumps([{"CG_ID_sample": "CASEA1", "organism": "Other", "reference": "NC_1"}])
    )
    monkeypatch.setattr(
        cfg.microsalt.database, "SQLALCHEMY_DATABASE_URI", str(dbm.engine.url)
    )
    suite = ReferenceSuite(
        validation_context,
        {"base_case": "first", "assembly_accession": "GCF_1", "organism_without_mlst": "Other"},
    )
    assert suite._fixtures({"R7"})["R7"].expect == "skip"
