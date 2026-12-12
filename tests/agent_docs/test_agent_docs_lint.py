"""Check the repository docs and exercise lint failures on small examples."""
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
LINT = REPO / "scripts" / "agent_docs_lint.py"
sys.path.insert(0, str(REPO))
from scripts import agent_docs_lint as lint


def test_repository_docs_and_skills():
    result = subprocess.run(
        [sys.executable, str(LINT)],
        cwd=REPO / "docs", text=True, capture_output=True, timeout=180, check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr


@pytest.fixture
def docs(tmp_path, monkeypatch):
    monkeypatch.setattr(lint, "ROOT", tmp_path)
    monkeypatch.setattr(lint, "DEFAULT_TARGETS", ["AGENTS.md"])
    (tmp_path / "nextflow.config").write_text(
        "params {\n    step = null\n}\nmanifest {\n    mainScript = 'main.nf'\n}\n"
    )
    (tmp_path / "AGENTS.md").write_text("Use `--step`.")
    return tmp_path


def test_lint_finds_skill_paths_from_another_directory(docs, monkeypatch):
    skill = docs / ".agent/skills/demo/SKILL.md"
    skill.parent.mkdir(parents=True)
    skill.write_text("See `bin/missing.py` and `runs/label_qc/cohort58`.")
    monkeypatch.chdir(skill.parent)
    assert lint.check_all() == [
        "path: .agent/skills/demo/SKILL.md: `bin/missing.py` does not exist"
    ]


def test_missing_explicit_target_is_reported(docs):
    assert lint.check_all(["missing.md"]) == ["target: missing.md does not exist"]


@pytest.mark.parametrize("content", [bytes(309), b"# Help\n" + bytes(20)], ids=["all-nul", "nul-tail"])
def test_corrupted_document_fails_the_command(docs, capsys, content):
    (docs / "AGENTS.md").write_bytes(content)
    assert lint.main(["--no-skills"]) == 1
    assert "AGENTS.md contains NUL bytes" in capsys.readouterr().out


def test_only_params_and_parser_options_count_as_flags(docs):
    (docs / "bin").mkdir()
    (docs / "bin/example.py").write_text("parser.add_argument('--example')")
    (docs / "AGENTS.md").write_text("Use --step --example --mainScript.")
    assert lint.check_all() == ["flag: AGENTS.md: `--mainScript` is not a known CLI flag"]


def test_lint_checks_relative_links_only(docs):
    (docs / "AGENTS.md").write_text("[release](/external/release.md) [guide](missing.md)")
    assert lint.check_all() == ["link: AGENTS.md: `missing.md` does not resolve"]


def test_filter_sets_allow_spaces_and_reject_unknown_labels(docs):
    (docs / "AGENTS.md").write_text("FILTER values { Somatic, Typo }")
    assert lint.check_all() == ["filters: AGENTS.md: unknown FILTER value(s) ['Typo']"]


def test_local_links_and_anchors_are_relative_to_the_document(docs):
    sub = docs / "docs"
    sub.mkdir()
    (sub / "intro.md").write_text(
        "# Group — review\n[valid](#group--review) [broken](#missing) [wrong](AGENTS.md)"
    )
    assert lint.check_all(["docs/intro.md"]) == [
        "anchor: docs/intro.md: `#missing` has no matching heading",
        "link: docs/intro.md: `AGENTS.md` does not resolve",
    ]


def test_skill_drift_and_default_budget_fail_the_command(docs, capsys):
    (docs / "AGENTS.md").write_text("x" * 8001)
    for directory in [".agent", ".codex"]:
        path = docs / directory / "skills/demo/SKILL.md"
        path.parent.mkdir(parents=True)
        path.write_text(directory)
    assert lint.main([]) == 1
    output = capsys.readouterr().out
    assert "budget: AGENTS.md is 8001 bytes > 8000" in output
    assert "skills: .codex/skills/demo/SKILL.md differs" in output
