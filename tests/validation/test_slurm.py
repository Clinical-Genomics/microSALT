"""SLURM accounting parsing and retry safety checks."""

import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "validation"))

from core import slurm  # noqa: E402
from core.orchestrator import Orchestrator  # noqa: E402
from core.state import RunRecord, State  # noqa: E402
from core.suite import RetryAction  # noqa: E402


def mock_sacct(monkeypatch, output, returncode=0):
    monkeypatch.setattr(slurm.shutil, "which", lambda command: "/usr/bin/sacct")
    monkeypatch.setattr(
        slurm.subprocess,
        "run",
        lambda *args, **kwargs: SimpleNamespace(stdout=output, returncode=returncode),
    )


def test_job_states_parses_sacct_output_with_or_without_trailing_delimiter(monkeypatch):
    mock_sacct(
        monkeypatch,
        "18102960|COMPLETED|\n"
        "18102972|FAILED|\n"
        "18102973|CANCELLED by 1234|\n"
        "18102974|COMPLETED+|\n"
        "18102975|RUNNING\n"
        "18102976||\n"
        "not-a-row\n",
    )
    assert slurm.job_states([str(n) for n in range(18102960, 18102977)]) == {
        "18102960": "COMPLETED",
        "18102972": "FAILED",
        "18102973": "CANCELLED",
        "18102974": "COMPLETED",
        "18102975": "RUNNING",
        "18102976": "UNKNOWN",
    }


def test_job_states_ignores_output_if_sacct_fails(monkeypatch):
    mock_sacct(monkeypatch, "18102960|COMPLETED|\n", returncode=1)
    assert slurm.job_states(["18102960"]) == {}


def test_retry_allows_terminal_sacct_states_and_blocks_running_or_missing(tmp_path, monkeypatch):
    state = State(tmp_path / "state.json")
    state.add_run(
        RunRecord(
            id="submit/reference/R5", phase="submit", test="reference", case="case",
            command="analyse", started="2026-01-01", duration_s=1, exit_code=1,
            log="old.log", slurm_ids=["18102960", "18102972"],
        )
    )
    action = RetryAction("submit/reference/R5", "R5", "submit")
    called = []
    suite = SimpleNamespace(
        retry_actions=lambda: [action], retry=lambda action_id: called.append(action_id)
    )
    orchestrator = Orchestrator.__new__(Orchestrator)
    orchestrator.state = state
    orchestrator.suites = [suite]

    mock_sacct(monkeypatch, "18102960|COMPLETED|\n18102972|RUNNING|\n")
    with pytest.raises(ValueError, match="18102972=RUNNING"):
        orchestrator.retry(action.id)
    assert not called

    mock_sacct(monkeypatch, "18102960|COMPLETED|\n")
    with pytest.raises(ValueError, match="18102972=UNKNOWN"):
        orchestrator.retry(action.id)
    assert not called

    mock_sacct(monkeypatch, "18102960|COMPLETED|\n18102972|FAILED|\n")
    orchestrator.retry(action.id)
    assert called == [action.id]


def test_run_status_treats_terminal_states_as_failed_without_completion_marker(tmp_path, monkeypatch):
    mock_sacct(monkeypatch, "1|COMPLETED|\n2|FAILED|\n")
    run = RunRecord(
        id="run", phase="submit", test="reference", case="case", command="analyse",
        started="2026-01-01", duration_s=1, exit_code=0, log="log",
        finishdir=str(tmp_path), slurm_ids=["1", "2"],
    )
    assert slurm.run_status(run) == "failed"
