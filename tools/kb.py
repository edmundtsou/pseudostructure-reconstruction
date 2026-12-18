#!/usr/bin/env python3
"""Git-native temporal knowledge graph CLI for multi-agent research coordination.

Stores decisions, measured findings, dead ends, literature reviews, retractions,
and open questions in ``docs/knowledge.json`` with explicit research areas
(``area``), typed graph edges (``links``), validity scopes (``under``), revisit
triggers (``reopen_if``), and epistemic trust tiers (``trust``).

Usage:
    python tools/kb.py brief
    python tools/kb.py map [--area AREA] [--current-only]
    python tools/kb.py graph <ID>
    python tools/kb.py next --owner <NAME> [--ttl-hours 4]
    python tools/kb.py claim <ID> --owner <NAME> [--scope PATH] [--ttl-hours 4]
    python tools/kb.py release <ID>
    python tools/kb.py claims
    python tools/kb.py query <term> [<term> ...] [--area AREA] [--kind KIND] [--current-only] [--json]
    python tools/kb.py stale [--if key=value ...]
    python tools/kb.py show <ID>
    python tools/kb.py add --id ID --kind KIND --area AREA --title TITLE --summary SUMMARY ...
    python tools/kb.py validate
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import re
import socket
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_KB_PATH = REPO_ROOT / "docs" / "knowledge.json"
DEFAULT_CLAIMS_DIR = REPO_ROOT / ".agent" / "claims"

VALID_KINDS = ("goal", "decision", "finding", "dead_end", "literature_review", "retracted", "open_question")
VALID_TRUST = ("human_confirmed", "measured", "agent_claim", "retracted")
VALID_RELS = ("builds_on", "supports", "contradicts", "supersedes", "reviews", "depends_on")
FORBIDDEN_PATH_MARKERS = ("/" + "home/", "/" + "Users/")
DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")


def load_kb(path: Path = DEFAULT_KB_PATH) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def save_kb(data: dict[str, Any], path: Path = DEFAULT_KB_PATH) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def current_era_map(kb: dict[str, Any], overrides: dict[str, str] | None = None) -> dict[str, str]:
    eras = {k: str(v["current"]) for k, v in kb.get("eras", {}).items()}
    if overrides:
        eras.update(overrides)
    return eras


def stale_reasons(entry: dict[str, Any], eras: dict[str, str]) -> list[str]:
    """Return human-readable mismatches between entry.under and current eras."""
    reasons: list[str] = []
    for key, val in (entry.get("under") or {}).items():
        if key not in eras:
            continue
        expected = eras[key]
        if isinstance(val, list):
            if expected not in val:
                reasons.append(f"{key}={val} (current: {expected})")
        elif str(val) != expected:
            reasons.append(f"{key}={val} (current: {expected})")
    return reasons


def entry_status_tag(entry: dict[str, Any], eras: dict[str, str]) -> str:
    if entry.get("kind") == "retracted" or entry.get("trust") == "retracted":
        return "RETRACTED"
    if entry.get("superseded_by"):
        return f"SUPERSEDED by {entry['superseded_by']}"
    mismatches = stale_reasons(entry, eras)
    if mismatches:
        return "ERA-STALE: " + "; ".join(mismatches)
    return "CURRENT"


def validate_kb(
    kb: dict[str, Any],
    *,
    repo_root: Path = REPO_ROOT,
    check_sources: bool = True,
) -> list[str]:
    errors: list[str] = []
    if not isinstance(kb, dict):
        return ["root must be a JSON object"]
    if "eras" not in kb or not isinstance(kb["eras"], dict):
        errors.append("missing or invalid top-level 'eras' object")
    if "entries" not in kb or not isinstance(kb["entries"], list):
        errors.append("missing or invalid top-level 'entries' list")
        return errors

    raw_text = json.dumps(kb, ensure_ascii=False)
    for marker in FORBIDDEN_PATH_MARKERS:
        if marker in raw_text:
            errors.append(f"machine-specific path marker {marker!r} found in knowledge base")

    entries = kb["entries"]
    seen_ids: set[str] = set()
    all_ids = {e.get("id") for e in entries if isinstance(e, dict) and e.get("id")}

    for idx, entry in enumerate(entries):
        if not isinstance(entry, dict):
            errors.append(f"entries[{idx}] must be an object")
            continue
        eid = entry.get("id", f"entries[{idx}]")
        if not isinstance(entry.get("id"), str) or not entry["id"].strip():
            errors.append(f"entries[{idx}]: missing non-empty string 'id'")
        elif entry["id"] in seen_ids:
            errors.append(f"{eid}: duplicate id")
        else:
            seen_ids.add(entry["id"])

        kind = entry.get("kind")
        if kind not in VALID_KINDS:
            errors.append(f"{eid}: invalid kind {kind!r} (expected one of {VALID_KINDS})")

        trust = entry.get("trust")
        if trust not in VALID_TRUST:
            errors.append(f"{eid}: invalid trust {trust!r} (expected one of {VALID_TRUST})")

        for req in ("title", "summary", "date", "area"):
            if not isinstance(entry.get(req), str) or not entry[req].strip():
                errors.append(f"{eid}: missing non-empty string '{req}'")

        if isinstance(entry.get("date"), str) and not DATE_RE.match(entry["date"]):
            errors.append(f"{eid}: date {entry['date']!r} must match YYYY-MM-DD")

        if not isinstance(entry.get("topic"), list) or not entry["topic"]:
            errors.append(f"{eid}: 'topic' must be a non-empty list of strings")

        if "under" in entry and not isinstance(entry["under"], dict):
            errors.append(f"{eid}: 'under' must be an object")

        if kind == "dead_end" and not (isinstance(entry.get("reopen_if"), str) and entry["reopen_if"].strip()):
            errors.append(f"{eid}: dead_end entry must specify a non-empty 'reopen_if' condition")

        if kind == "retracted":
            if trust != "retracted":
                errors.append(f"{eid}: retracted entry must have trust='retracted'")
            if not (isinstance(entry.get("why_wrong"), str) and entry["why_wrong"].strip()):
                errors.append(f"{eid}: retracted entry must specify a non-empty 'why_wrong' reason")

        superseded = entry.get("superseded_by")
        if superseded is not None:
            if not isinstance(superseded, str) or superseded not in all_ids:
                errors.append(f"{eid}: superseded_by {superseded!r} does not reference a known id")
            elif superseded == eid:
                errors.append(f"{eid}: cannot supersede itself")

        links = entry.get("links", [])
        if not isinstance(links, list):
            errors.append(f"{eid}: 'links' must be a list of {{rel, target}} objects")
        else:
            for link in links:
                if not isinstance(link, dict):
                    errors.append(f"{eid}: link must be an object, got {link!r}")
                    continue
                rel = link.get("rel")
                target = link.get("target")
                if rel not in VALID_RELS:
                    errors.append(f"{eid}: invalid link rel {rel!r} (expected one of {VALID_RELS})")
                if not isinstance(target, str) or target not in all_ids:
                    errors.append(f"{eid}: link target {target!r} does not reference a known id")
                elif target == eid:
                    errors.append(f"{eid}: link cannot target itself")

        sources = entry.get("sources", [])
        if not isinstance(sources, list):
            errors.append(f"{eid}: 'sources' must be a list of repo-relative paths")
        elif check_sources:
            for src in sources:
                if not isinstance(src, str) or not src.strip():
                    errors.append(f"{eid}: invalid source path {src!r}")
                    continue
                if src.startswith("/") or ".." in Path(src).parts:
                    errors.append(f"{eid}: source path must be repo-relative: {src!r}")
                elif not (repo_root / src).exists():
                    errors.append(f"{eid}: referenced source does not exist: {src}")

    return errors


def format_entry(entry: dict[str, Any], eras: dict[str, str], *, verbose: bool = False) -> str:
    tag = entry_status_tag(entry, eras)
    lines = [
        f"[{entry['id']}] ({entry['area']} | {entry['kind']} | {entry['trust']} | {tag}) {entry['title']}",
        f"  Summary: {entry['summary']}",
    ]
    if entry.get("reopen_if"):
        lines.append(f"  Reopen if: {entry['reopen_if']}")
    if entry.get("why_wrong"):
        lines.append(f"  Why wrong: {entry['why_wrong']}")
    if entry.get("links"):
        link_str = ", ".join(f"{l['rel']}->{l['target']}" for l in entry["links"])
        lines.append(f"  Links: {link_str}")
    if verbose or tag != "CURRENT":
        if entry.get("under"):
            under_str = ", ".join(f"{k}={v}" for k, v in entry["under"].items())
            lines.append(f"  Under: {under_str}")
        if entry.get("sources"):
            lines.append(f"  Sources: {', '.join(entry['sources'])}")
        lines.append(f"  Date: {entry['date']} | Topics: {', '.join(entry.get('topic', []))}")
    return "\n".join(lines)


def search_entries(
    kb: dict[str, Any],
    terms: list[str],
    *,
    kind: str | None = None,
    area: str | None = None,
    include_inactive: bool = True,
) -> list[dict[str, Any]]:
    eras = current_era_map(kb)
    lowered = [t.lower() for t in terms]
    hits: list[dict[str, Any]] = []
    for entry in kb.get("entries", []):
        if kind and entry.get("kind") != kind:
            continue
        if area and entry.get("area", "").lower() != area.lower():
            continue
        if not include_inactive and entry_status_tag(entry, eras) != "CURRENT":
            continue
        haystack = " ".join(
            [
                str(entry.get("id", "")),
                str(entry.get("area", "")),
                str(entry.get("kind", "")),
                str(entry.get("title", "")),
                str(entry.get("summary", "")),
                str(entry.get("reopen_if", "")),
                str(entry.get("why_wrong", "")),
                " ".join(entry.get("topic", [])),
                " ".join(entry.get("sources", [])),
                " ".join(f"{k}={v}" for k, v in (entry.get("under") or {}).items()),
            ]
        ).lower()
        if all(term in haystack for term in lowered):
            hits.append(entry)
    return hits


def parse_kv(pairs: list[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in pairs:
        if "=" not in item:
            raise ValueError(f"expected key=value, got {item!r}")
        k, v = item.split("=", 1)
        out[k.strip()] = v.strip()
    return out


def parse_links(raw_links: list[str]) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    for item in raw_links:
        if ":" not in item:
            raise ValueError(f"expected rel:TARGET_ID, got {item!r}")
        rel, target = item.split(":", 1)
        out.append({"rel": rel.strip(), "target": target.strip()})
    return out


def _now_utc() -> dt.datetime:
    return dt.datetime.now(dt.timezone.utc)


def _claim_path(claims_dir: Path, task_id: str) -> Path:
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", task_id)
    return claims_dir / f"{safe}.json"


def _read_claim(path: Path) -> dict[str, Any] | None:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        expires = dt.datetime.fromisoformat(data["expires_utc"])
        if expires <= _now_utc():
            path.unlink(missing_ok=True)
            return None
        return data
    except Exception:
        return None


def list_active_claims(claims_dir: Path = DEFAULT_CLAIMS_DIR) -> dict[str, dict[str, Any]]:
    active: dict[str, dict[str, Any]] = {}
    if not claims_dir.exists():
        return active
    for p in sorted(claims_dir.glob("*.json")):
        data = _read_claim(p)
        if data and data.get("task_id"):
            active[data["task_id"]] = data
    return active


def atomic_claim(
    task_id: str,
    owner: str,
    *,
    scope: str = "",
    ttl_hours: float = 4.0,
    claims_dir: Path = DEFAULT_CLAIMS_DIR,
) -> tuple[bool, dict[str, Any]]:
    """Atomically claim task_id using O_CREAT|O_EXCL; cleans expired claims first."""
    claims_dir.mkdir(parents=True, exist_ok=True)
    path = _claim_path(claims_dir, task_id)
    if path.exists():
        existing = _read_claim(path)
        if existing is not None:
            return False, existing
    now = _now_utc()
    payload = {
        "task_id": task_id,
        "owner": owner,
        "scope": scope,
        "claimed_utc": now.isoformat(timespec="seconds"),
        "expires_utc": (now + dt.timedelta(hours=ttl_hours)).isoformat(timespec="seconds"),
        "pid": os.getpid(),
        "host": socket.gethostname(),
    }
    try:
        fd = os.open(str(path), os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    except FileExistsError:
        existing = _read_claim(path) or {"task_id": task_id, "owner": "unknown"}
        return False, existing
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(payload, indent=2) + "\n")
    return True, payload


def release_claim(task_id: str, *, claims_dir: Path = DEFAULT_CLAIMS_DIR) -> bool:
    path = _claim_path(claims_dir, task_id)
    if path.exists():
        path.unlink(missing_ok=True)
        return True
    return False


def cmd_brief(args: argparse.Namespace) -> int:
    kb = load_kb(args.kb)
    eras = current_era_map(kb)
    entries = kb.get("entries", [])
    claims = list_active_claims(args.claims_dir)

    print("=== CURRENT PROJECT ERAS ===")
    for key, meta in kb.get("eras", {}).items():
        since = meta.get("since", "?")
        note = meta.get("note", "")
        print(f"  - {key}: {meta['current']} (since {since}){' — ' + note if note else ''}")

    goals = [e for e in entries if e.get("kind") == "goal" and entry_status_tag(e, eras) == "CURRENT"]
    confirmed = [
        e
        for e in entries
        if e.get("trust") == "human_confirmed"
        and e.get("kind") != "goal"
        and entry_status_tag(e, eras) == "CURRENT"
    ]
    active_findings = [
        e
        for e in entries
        if e.get("kind") in ("finding", "decision")
        and e.get("trust") != "human_confirmed"
        and entry_status_tag(e, eras) == "CURRENT"
    ]
    lit_reviews = [e for e in entries if e.get("kind") == "literature_review" and entry_status_tag(e, eras) == "CURRENT"]
    open_qs = [e for e in entries if e.get("kind") == "open_question" and entry_status_tag(e, eras) == "CURRENT"]
    dead_ends = [e for e in entries if e.get("kind") == "dead_end"]
    stale_count = sum(1 for e in entries if stale_reasons(e, eras) and not e.get("superseded_by"))
    retracted_count = sum(1 for e in entries if e.get("kind") == "retracted")

    if goals:
        print(f"\n=== ACTIVE GOALS ({len(goals)}) ===")
        for e in goals:
            links = ""
            if e.get("links"):
                links = " [" + ", ".join(f"{l['rel']}->{l['target']}" for l in e["links"]) + "]"
            claim_note = f" [CLAIMED by {claims[e['id']]['owner']}]" if e["id"] in claims else ""
            print(f"  [{e['id']}] ({e['area']}) {e['title']}{links}{claim_note}")
            print(f"          {e['summary']}")

    if claims:
        print(f"\n=== ACTIVE CLAIMS ({len(claims)}) ===")
        for tid, meta in claims.items():
            scope_s = f" | scope={meta['scope']}" if meta.get("scope") else ""
            print(f"  [{tid}] owner={meta['owner']} (expires {meta['expires_utc']}{scope_s})")

    print(f"\n=== HARD CONSTRAINTS (human_confirmed: {len(confirmed)}) ===")
    for e in confirmed:
        print(f"  [{e['id']}] ({e['area']}) {e['title']}")

    print(f"\n=== ACTIVE FINDINGS & DECISIONS ({len(active_findings)}) ===")
    for e in active_findings:
        print(f"  [{e['id']}] ({e['area']} | {e['trust']}) {e['title']}")

    print(f"\n=== LITERATURE REVIEWS ({len(lit_reviews)}) ===")
    for e in lit_reviews:
        print(f"  [{e['id']}] ({e['area']}) {e['title']}")

    if open_qs:
        print(f"\n=== OPEN QUESTIONS ({len(open_qs)}) ===")
        for e in open_qs:
            print(f"  [{e['id']}] ({e['area']}) {e['title']}")

    print(
        f"\nIndex totals: {len(entries)} entries | {len(lit_reviews)} lit reviews | "
        f"{len(dead_ends)} dead_ends ({stale_count} era-stale across index, {retracted_count} retracted)."
    )
    print("Tip: run `python tools/kb.py map` for an area-by-area view, or `kb.py query <topic>`.")
    return 0


def cmd_map(args: argparse.Namespace) -> int:
    kb = load_kb(args.kb)
    eras = current_era_map(kb)
    by_area: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for entry in kb.get("entries", []):
        if args.area and entry.get("area", "").lower() != args.area.lower():
            continue
        if args.current_only and entry_status_tag(entry, eras) != "CURRENT":
            continue
        by_area[entry.get("area", "uncategorized")].append(entry)

    if not by_area:
        print("No matching entries.")
        return 0

    for area in sorted(by_area):
        items = by_area[area]
        print(f"\n=== AREA: {area} ({len(items)} entries) ===")
        for e in items:
            tag = entry_status_tag(e, eras)
            short_tag = "CURRENT" if tag == "CURRENT" else tag.split(":")[0]
            links = ""
            if e.get("links"):
                links = " [" + ", ".join(f"{l['rel']}->{l['target']}" for l in e["links"]) + "]"
            print(f"  [{e['id']}] ({e['kind']:17s} | {short_tag:10s}) {e['title']}{links}")
    return 0


def cmd_graph(args: argparse.Namespace) -> int:
    kb = load_kb(args.kb)
    eras = current_era_map(kb)
    by_id = {e["id"]: e for e in kb.get("entries", [])}
    target = by_id.get(args.id)
    if not target:
        print(f"Entry not found: {args.id}", file=sys.stderr)
        return 1

    print(format_entry(target, eras, verbose=True))

    outgoing = list(target.get("links", []))
    if target.get("superseded_by"):
        outgoing.append({"rel": "superseded_by", "target": target["superseded_by"]})

    incoming: list[tuple[str, str]] = []
    for other in kb.get("entries", []):
        if other["id"] == args.id:
            continue
        for link in other.get("links", []):
            if link["target"] == args.id:
                incoming.append((other["id"], link["rel"]))
        if other.get("superseded_by") == args.id:
            incoming.append((other["id"], "superseded_by"))

    print("\nOutgoing edges:")
    if not outgoing:
        print("  (none)")
    for edge in outgoing:
        other = by_id.get(edge["target"])
        title = other["title"] if other else "(missing)"
        print(f"  --{edge['rel']}--> [{edge['target']}] {title}")

    print("\nIncoming edges:")
    if not incoming:
        print("  (none)")
    for src_id, rel in incoming:
        other = by_id.get(src_id)
        title = other["title"] if other else "(missing)"
        print(f"  [{src_id}] --{rel}--> {args.id}  ({title})")
    return 0


def cmd_query(args: argparse.Namespace) -> int:
    kb = load_kb(args.kb)
    eras = current_era_map(kb)
    hits = search_entries(
        kb,
        args.terms,
        kind=args.kind,
        area=args.area,
        include_inactive=not args.current_only,
    )
    if args.json:
        payload = [{**e, "_status": entry_status_tag(e, eras)} for e in hits]
        print(json.dumps(payload, indent=2, ensure_ascii=False))
        return 0
    if not hits:
        print("No matching knowledge entries.")
        return 0
    for entry in hits:
        print(format_entry(entry, eras, verbose=args.verbose))
        print()
    return 0


def cmd_show(args: argparse.Namespace) -> int:
    kb = load_kb(args.kb)
    eras = current_era_map(kb)
    for entry in kb.get("entries", []):
        if entry.get("id") == args.id:
            print(format_entry(entry, eras, verbose=True))
            return 0
    print(f"Entry not found: {args.id}", file=sys.stderr)
    return 1


def cmd_stale(args: argparse.Namespace) -> int:
    kb = load_kb(args.kb)
    overrides = parse_kv(args.if_changed or [])
    eras = current_era_map(kb, overrides=overrides)
    found = 0
    for entry in kb.get("entries", []):
        if entry.get("superseded_by") or entry.get("kind") == "retracted":
            continue
        reasons = stale_reasons(entry, eras)
        if reasons:
            found += 1
            print(f"[{entry['id']}] ({entry['area']} | {entry['kind']} | {entry['trust']}) {entry['title']}")
            print(f"  Stale because: {'; '.join(reasons)}")
            if entry.get("reopen_if"):
                print(f"  Reopen if: {entry['reopen_if']}")
    if found == 0:
        print("No era-stale active entries.")
    return 0


def cmd_add(args: argparse.Namespace) -> int:
    kb = load_kb(args.kb)
    entry: dict[str, Any] = {
        "id": args.id,
        "kind": args.kind,
        "area": args.area.strip(),
        "topic": [t.strip() for t in args.topic.split(",") if t.strip()],
        "title": args.title.strip(),
        "summary": args.summary.strip(),
        "trust": args.trust,
        "under": parse_kv(args.under or []),
        "sources": [s.strip() for s in (args.sources or []) if s.strip()],
        "date": args.date or dt.date.today().isoformat(),
    }
    if args.links:
        entry["links"] = parse_links(args.links)
    if args.reopen_if:
        entry["reopen_if"] = args.reopen_if.strip()
    if args.why_wrong:
        entry["why_wrong"] = args.why_wrong.strip()
    if args.superseded_by:
        entry["superseded_by"] = args.superseded_by.strip()

    kb.setdefault("entries", []).append(entry)
    errors = validate_kb(kb, repo_root=args.repo_root, check_sources=not args.no_check_sources)
    if errors:
        print("Cannot add entry; validation failed:", file=sys.stderr)
        for err in errors:
            print(f"  - {err}", file=sys.stderr)
        return 1

    save_kb(kb, args.kb)
    print(f"Added {entry['id']} to {args.kb}.")
    return 0


def cmd_validate(args: argparse.Namespace) -> int:
    kb = load_kb(args.kb)
    errors = validate_kb(kb, repo_root=args.repo_root, check_sources=not args.no_check_sources)
    if errors:
        print("Knowledge base validation failed:", file=sys.stderr)
        for err in errors:
            print(f"  - {err}", file=sys.stderr)
        return 1
    print(f"Knowledge base valid ({len(kb.get('entries', []))} entries).")
    return 0


def cmd_claims(args: argparse.Namespace) -> int:
    claims = list_active_claims(args.claims_dir)
    if not claims:
        print("No active claims.")
        return 0
    for tid, meta in claims.items():
        scope_s = f" | scope={meta['scope']}" if meta.get("scope") else ""
        print(f"[{tid}] owner={meta['owner']} | claimed={meta['claimed_utc']} | expires={meta['expires_utc']}{scope_s}")
    return 0


def cmd_claim(args: argparse.Namespace) -> int:
    ok, meta = atomic_claim(
        args.id,
        args.owner,
        scope=args.scope or "",
        ttl_hours=args.ttl_hours,
        claims_dir=args.claims_dir,
    )
    if not ok:
        print(
            f"Already claimed: {args.id} is held by {meta.get('owner')} until {meta.get('expires_utc')}.",
            file=sys.stderr,
        )
        return 1
    print(f"Claimed {args.id} for {args.owner} (expires {meta['expires_utc']}).")
    return 0


def cmd_release(args: argparse.Namespace) -> int:
    if release_claim(args.id, claims_dir=args.claims_dir):
        print(f"Released claim on {args.id}.")
        return 0
    print(f"No active claim found for {args.id}.")
    return 0


def cmd_next(args: argparse.Namespace) -> int:
    """Atomically claim the next unclaimed active open_question or goal."""
    kb = load_kb(args.kb)
    eras = current_era_map(kb)
    entries = kb.get("entries", [])
    # Prioritize active goals first, then active open questions
    candidates = [
        e for e in entries if e.get("kind") == "goal" and entry_status_tag(e, eras) == "CURRENT"
    ] + [
        e for e in entries if e.get("kind") == "open_question" and entry_status_tag(e, eras) == "CURRENT"
    ]
    if args.area:
        candidates = [e for e in candidates if e.get("area", "").lower() == args.area.lower()]

    for entry in candidates:
        ok, meta = atomic_claim(
            entry["id"],
            args.owner,
            scope=args.scope or f"area:{entry['area']}",
            ttl_hours=args.ttl_hours,
            claims_dir=args.claims_dir,
        )
        if ok:
            print(f"=== CLAIMED NEXT SLICE: {entry['id']} (owner={args.owner}, expires={meta['expires_utc']}) ===")
            print(format_entry(entry, eras, verbose=True))
            print(f"\nNext steps: run `python tools/kb.py graph {entry['id']}` to see prior findings,")
            print(f"record new results with `python tools/kb.py add ...`, and release with `python tools/kb.py release {entry['id']}`.")
            return 0

    print("All matching active goals and open questions are currently claimed. Run `python tools/kb.py claims` to inspect.")
    return 1


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--kb", type=Path, default=DEFAULT_KB_PATH, help="path to knowledge.json")
    parser.add_argument("--claims-dir", type=Path, default=DEFAULT_CLAIMS_DIR, help=argparse.SUPPRESS)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT, help=argparse.SUPPRESS)
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_brief = sub.add_parser("brief", help="print current eras, active goals/claims, hard constraints, findings, and open questions")
    p_brief.set_defaults(func=cmd_brief)

    p_next = sub.add_parser("next", help="atomically claim the next unclaimed active goal or open question")
    p_next.add_argument("--owner", required=True, help="agent identifier claiming the slice")
    p_next.add_argument("--area", help="optional research area filter")
    p_next.add_argument("--scope", help="optional file/directory scope note")
    p_next.add_argument("--ttl-hours", type=float, default=4.0, help="claim expiry in hours (default: 4)")
    p_next.set_defaults(func=cmd_next)

    p_claim = sub.add_parser("claim", help="atomically claim a specific task/goal ID")
    p_claim.add_argument("id")
    p_claim.add_argument("--owner", required=True)
    p_claim.add_argument("--scope", help="optional file/directory scope note")
    p_claim.add_argument("--ttl-hours", type=float, default=4.0)
    p_claim.set_defaults(func=cmd_claim)

    p_rel = sub.add_parser("release", help="release a claimed task/goal ID")
    p_rel.add_argument("id")
    p_rel.set_defaults(func=cmd_release)

    p_claims = sub.add_parser("claims", help="list currently active local agent claims")
    p_claims.set_defaults(func=cmd_claims)

    p_map = sub.add_parser("map", help="display the knowledge graph grouped by research area")
    p_map.add_argument("--area", help="filter to a single research area")
    p_map.add_argument("--current-only", action="store_true", help="only show CURRENT entries")
    p_map.set_defaults(func=cmd_map)

    p_graph = sub.add_parser("graph", help="inspect incoming and outgoing provenance edges around an entry ID")
    p_graph.add_argument("id")
    p_graph.set_defaults(func=cmd_graph)

    p_query = sub.add_parser("query", help="search entries by keyword(s) with automatic era-staleness flags")
    p_query.add_argument("terms", nargs="*", help="search terms (all must match)")
    p_query.add_argument("--kind", choices=VALID_KINDS, help="filter by entry kind")
    p_query.add_argument("--area", help="filter by research area")
    p_query.add_argument("--current-only", action="store_true", help="only show CURRENT entries")
    p_query.add_argument("-v", "--verbose", action="store_true", help="show under/sources/date for all hits")
    p_query.add_argument("--json", action="store_true", help="emit JSON output")
    p_query.set_defaults(func=cmd_query)

    p_show = sub.add_parser("show", help="show full details for a single entry ID")
    p_show.add_argument("id")
    p_show.set_defaults(func=cmd_show)

    p_stale = sub.add_parser("stale", help="list active entries whose `under` assumptions diverge from current eras")
    p_stale.add_argument("--if", dest="if_changed", action="append", metavar="KEY=VALUE",
                         help="simulate an era change to see what would become stale")
    p_stale.set_defaults(func=cmd_stale)

    p_add = sub.add_parser("add", help="append a validated entry to knowledge.json")
    p_add.add_argument("--id", required=True)
    p_add.add_argument("--kind", required=True, choices=VALID_KINDS)
    p_add.add_argument("--area", required=True, help="research area (e.g. reconstruction, cross_species, aki_injury, residual_niche, generality, pathways_statistics, literature, segmentation)")
    p_add.add_argument("--topic", required=True, help="comma-separated topic tags")
    p_add.add_argument("--title", required=True)
    p_add.add_argument("--summary", required=True)
    p_add.add_argument("--trust", default="agent_claim", choices=VALID_TRUST)
    p_add.add_argument("--under", action="append", metavar="KEY=VALUE", help="assumption/era dependency (repeatable)")
    p_add.add_argument("--link", dest="links", action="append", metavar="REL:TARGET_ID", help="typed graph edge, e.g. builds_on:D-002 (repeatable)")
    p_add.add_argument("--reopen-if", help="required for dead_end: what would justify revisiting")
    p_add.add_argument("--why-wrong", help="required for retracted: why the prior claim was wrong")
    p_add.add_argument("--superseded-by", help="ID of the entry that supersedes this one")
    p_add.add_argument("--source", dest="sources", action="append", help="repo-relative source path (repeatable)")
    p_add.add_argument("--date", help="YYYY-MM-DD (default: today)")
    p_add.add_argument("--no-check-sources", action="store_true", help="skip checking that source files exist")
    p_add.set_defaults(func=cmd_add)

    p_val = sub.add_parser("validate", help="validate knowledge.json schema, references, and hygiene")
    p_val.add_argument("--no-check-sources", action="store_true", help="skip checking that source files exist")
    p_val.set_defaults(func=cmd_validate)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
