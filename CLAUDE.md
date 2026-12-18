# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

@AGENTS.md

The imported `AGENTS.md` holds the authoritative project rules. This file adds what it leaves out.
Like every tracked file, it must contain no machine-local absolute paths: the hygiene gate rejects them.

## Commands not covered above

```bash
pytest tests -q                                   # full synthetic suite, about 20 s
pytest tests/test_ordered_registration.py -q      # one module
pytest "tests/test_ordered_registration.py::test_partial_reverse_path_does_not_stretch_to_reference_endpoints"
python tools/kb.py brief                          # current eras, hard constraints, active findings, open questions
python tools/kb.py query <topic>                  # check prior work, dead ends, and era-staleness before exploring
python tools/kb.py validate                       # validate docs/knowledge.json schema and source links
python tools/agent_gates.py --fast                # staged hygiene + stage order + 06 column audit + source-divergence warning
python tools/agent_gates.py                       # adds the synthetic dry-run of 06 and pytest
python tools/notebook_dryrun.py --notebook analysis/notebooks/<nb>.ipynb   # run cells on synthetic data (default: 06)
python tools/stage_notebooks_without_outputs.py --list                     # report notebooks with outputs, change nothing
```

`agent_gates.py` rewrites the tracked file `.agent/gates.json` on every run. Do not commit that change
unless you meant to. Run `check_repository_hygiene.py` without flags and it inspects the working tree. That check fails
while notebooks hold live outputs, which is normal. The commit gate is `--staged`.

## Working-tree safety

The working notebooks usually hold executed outputs and uncommitted runs. That is why `git status`
lists every notebook as modified. Stage only the paths you changed, by name. Never run `git add -A`,
`git add analysis/notebooks`, `git checkout -- <notebook>`, `git stash`, or `nbconvert --inplace`
on them. Any of these either commits outputs or destroys results that cannot be recovered. Before
regenerating or overwriting a notebook, check that its source does not diverge from HEAD; the
`agent_gates.py` warning reports this.

## Two analysis lines

**Established pseudospace pipeline (notebooks 01–14).**
- 01 builds `tubule_by_gene/*.h5ad` from Visium HD and segmentations.
- 02 is mouse-only DPT.
- 03 builds the cross-species shared space and the PT DPT that 05, 06 and 07 consume.
- 13 produces the PT scFates coordinate. 12 builds pathway remodeling on it. 14 draws figures from
  the saved outputs of 12 and 13 and refits nothing.
- 04 and 08–11 are comparisons and validations.

Notebooks 31 and 32 finish the PT pathway analysis: 31 chooses the method with a balanced
specimen-relabeling control (`pseudospace/pathway_calibration.py`), and 32 builds the paper story
from 31's frozen list. Read `docs/results/archive/pt-pathway-method-selection.md` before quoting pathway
counts. Constant-offset pathway screens (whole-PT, S1/S2/S3, `T_level`, `T_total`) are not
specific in this cohort; the primary pathway statistic is `T_spatial`.

Generated `.py` mirrors exist for 02–14. The mirror list in AGENTS.md omits 10, 11 and 14, but they
follow the same naming rule. Notebooks 01 and 15+ have no mirror.

**Current paper & COAST line (`analysis/paper/`, `analysis/other_tissues/`).** COAST
(`results/coast_runs/{aki,hvm}`) on `v4fix` mouse segmentations is the finalized reconstruction method
(user, 2026-11-12). Check `python tools/kb.py brief` and `docs/paper/story_freeze.md` for active
manuscript claims, residual-geography supplements, and cross-tissue generality results.

**Repeated-structure ("pseudostructure") exploration archive (notebooks 15–114).** Earlier method
development and benchmark notebooks (15–53 pre-COAST; 56–114 package/ablation/biology screens).
`docs/results/archive/pseudostructure-current-state.md` is a historical pre-COAST checkpoint (2026-10-05) and
`docs/results/archive/pseudostructure-research-ledger.md` holds detailed pre-COAST protocols and results.
Do not treat pre-`v4fix`/pre-COAST dead ends as permanent bans without checking `python tools/kb.py query`
for their `under` era and `reopen_if` trigger. When adding a new experiment notebook, follow the same
self-contained skeleton:
- Locate `REPO` by walking up to `pseudospace/` and add it to `sys.path`.
- Accept `--data-root`/`--results-root` via `parse_known_args` with `PSEUDOSPACE_*` env fallback.
- Put reusable logic in `pseudospace/<module>.py` with a matching `tests/test_<module>.py`.
- Record new findings, dead ends (with `--reopen-if`), or retractions (with `--why-wrong`) in
  `docs/knowledge.json` via `python tools/kb.py add`.
