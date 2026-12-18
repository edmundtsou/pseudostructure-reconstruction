"""Tests for the git-native temporal knowledge graph (docs/knowledge.json + tools/kb.py)."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
KB_MODULE_PATH = REPO_ROOT / "tools" / "kb.py"


def _load_kb_module():
    spec = importlib.util.spec_from_file_location("kb_tool", KB_MODULE_PATH)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_repo_knowledge_base_is_valid() -> None:
    kb_mod = _load_kb_module()
    kb = kb_mod.load_kb(REPO_ROOT / "docs" / "knowledge.json")
    errors = kb_mod.validate_kb(kb, repo_root=REPO_ROOT, check_sources=True)
    assert errors == []


def test_staleness_and_status_tags() -> None:
    kb_mod = _load_kb_module()
    eras = {"segmentation": "v4fix", "method": "coast"}

    current = {"id": "A", "kind": "finding", "trust": "measured", "under": {"method": "coast"}}
    assert kb_mod.entry_status_tag(current, eras) == "CURRENT"

    stale = {"id": "B", "kind": "dead_end", "trust": "measured", "under": {"segmentation": "old_seg"}}
    tag = kb_mod.entry_status_tag(stale, eras)
    assert tag.startswith("ERA-STALE:")
    assert "segmentation=old_seg" in tag

    superseded = {"id": "C", "kind": "dead_end", "trust": "measured", "superseded_by": "A"}
    assert kb_mod.entry_status_tag(superseded, eras) == "SUPERSEDED by A"

    retracted = {"id": "D", "kind": "retracted", "trust": "retracted"}
    assert kb_mod.entry_status_tag(retracted, eras) == "RETRACTED"


def test_validation_enforces_guardrails_and_links() -> None:
    kb_mod = _load_kb_module()
    bad_kb = {
        "eras": {"method": {"current": "coast", "since": "2026-11-12"}},
        "entries": [
            {
                "id": "X-1",
                "kind": "dead_end",
                "area": "generality",
                "topic": ["test"],
                "title": "Missing reopen_if",
                "summary": "Failed.",
                "trust": "measured",
                "links": [{"rel": "builds_on", "target": "DOES-NOT-EXIST"}],
                "date": "2026-12-18",
            },
            {
                "id": "R-1",
                "kind": "retracted",
                "area": "generality",
                "topic": ["test"],
                "title": "Missing why_wrong",
                "summary": "Was wrong.",
                "trust": "agent_claim",
                "date": "2026-12-18",
            },
        ],
    }
    errors = kb_mod.validate_kb(bad_kb, repo_root=REPO_ROOT, check_sources=False)
    assert any("reopen_if" in e for e in errors)
    assert any("DOES-NOT-EXIST" in e for e in errors)
    assert any("trust='retracted'" in e for e in errors)
    assert any("why_wrong" in e for e in errors)


def test_cli_add_map_graph_query_and_stale(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    kb_mod = _load_kb_module()
    kb_path = tmp_path / "knowledge.json"
    kb_path.write_text(
        json.dumps(
            {
                "schema_version": 2,
                "eras": {"method": {"current": "coast", "since": "2026-11-12"}},
                "entries": [
                    {
                        "id": "D-1",
                        "kind": "decision",
                        "area": "reconstruction",
                        "topic": ["coast"],
                        "title": "Use COAST",
                        "summary": "Finalized.",
                        "trust": "human_confirmed",
                        "under": {"method": "coast"},
                        "sources": [],
                        "date": "2026-11-12",
                    }
                ],
            }
        ),
        encoding="utf-8",
    )

    rc = kb_mod.main(
        [
            "--kb",
            str(kb_path),
            "add",
            "--id",
            "X-99",
            "--kind",
            "dead_end",
            "--area",
            "generality",
            "--topic",
            "liver,tiles",
            "--title",
            "Liver tiles failed",
            "--summary",
            "Mixed-cell tiles did not separate portal-central axis.",
            "--trust",
            "measured",
            "--under",
            "method=coast",
            "--link",
            "builds_on:D-1",
            "--reopen-if",
            "Segmented single-hepatocyte units are available.",
            "--date",
            "2026-12-18",
            "--no-check-sources",
        ]
    )
    assert rc == 0

    rc = kb_mod.main(["--kb", str(kb_path), "map", "--area", "generality"])
    assert rc == 0
    out = capsys.readouterr().out
    assert "AREA: generality" in out
    assert "builds_on->D-1" in out

    rc = kb_mod.main(["--kb", str(kb_path), "graph", "D-1"])
    assert rc == 0
    out = capsys.readouterr().out
    assert "[X-99] --builds_on--> D-1" in out

    rc = kb_mod.main(["--kb", str(kb_path), "stale", "--if", "method=coast_v2"])
    assert rc == 0
    out = capsys.readouterr().out
    assert "X-99" in out
    assert "method=coast (current: coast_v2)" in out
