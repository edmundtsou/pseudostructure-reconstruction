# Documentation & Project Knowledge Map

Start here before exploring or editing analyses.

## Quick start (for humans and agents)

```bash
python tools/kb.py brief              # Current eras, hard constraints, active findings, open questions
python tools/kb.py map                # Project knowledge graph grouped by research area & literature reviews
python tools/kb.py query <topic>      # Search prior work, dead ends, and era-staleness flags
python tools/kb.py graph <ID>         # Inspect typed provenance edges around an entry (e.g. F-003)
```

## Directory layout

| Path | Purpose | Status |
|---|---|---|
| [knowledge.json](knowledge.json) | Structured temporal knowledge graph (eras, decisions, findings, dead ends, literature reviews, open questions, typed links) | **Canonical index** |
| [paper/](paper/README.md) | Active COAST + `v4fix` manuscript, `story_freeze.md`, `open_items.md`, novelty/citation ledgers, and `citation_checks/` | **Active** (`paper/archive/` holds superseded drafts) |
| [results/](results/README.md) | Active post-`v4fix` / COAST analyses (residual geography, niche deconfounding, cross-tissue generality) | **Active** (`results/archive/` holds pre-`v4fix`/pre-COAST results) |
| [research/](research/) | Literature reviews and full-text notes (continuous analysis, methods survey, AKI datasets, repair niches, androgen S3, disease genetics) | **Reference** (indexed in `knowledge.json`) |
| [architecture/](architecture/overview.md) | Segmentation architecture decision records (ADRs 0001–0005) | **Active reference** |
| [workflows/](workflows/pseudospace.md) | Pipeline and workflow guides | **Reference** |
| [data/access.md](data/access.md) | Private data layout and path conventions | **Active reference** |
| [legacy.md](legacy.md) | Provenance policy for `legacy/` | **Policy** |
