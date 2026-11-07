# CLAUDE.md — working on the Theory of Distinction

## The repository
- `theory/` — the theory (English). `THEORY.md` is the master file; domain files `STP`, `LNS`, `BOD`, `OBS`, `FLV`, `GRV`. `DEAD.md` holds what failed (retractions are marked, never deleted). `NEXT.md` holds directions, not results. `MAP.md` lists sources and every check.
- `checks/` — reproducible scripts, one per result (`python3 checks/<name>.py`). Use `OMP_NUM_THREADS=1` for the heavy numerical ones on small machines. Shared code lives in `checks/*_lib.py`, data in `checks/data/`.
- `papers/` (drafts), `literature/` (notes on outside work), `archive/` (old layers, read-only), `neural_listener/` (parked side track; do not read unless needed).

## How we work
- Computation is the arbiter. Label claims T (computed or proved), S (structural reading) or H (hypothesis, with a rough %).
- Order of work: compute first, freeze predictions (with a hash) before testing, read the literature afterwards. The web is a check, not a source of direction.
- The grounding rule: an idea counts only as a computable quantity that predicts something not put in. Test it against a null model of the same grammar. Reduce it to s/p (everything scale-free depends on one ratio). Structural similarity alone is not a connection.
- Before calling a result new, search the corpus (`theory/`, then `archive/`) and the literature. Rediscoveries happen and are recorded as such.
- Files grow by addition. Grounded results go to the domain files with a check, the dead go to `DEAD.md`, directions go to `NEXT.md`.
- Read PARI values as exact rationals (`Fraction(str(x))`), never through `int()`: a truncation once killed a true result (DEAD §0).

## Delegating web research
- Use the `webresearcher` subagent (`.claude/agents/webresearcher.md`, a Sonnet model) for every web lookup: papers, definitions, constants, data tables. Give it one precise question per call, and run independent questions in parallel.
- It returns facts with sources. Compare them with our own computation, and record the comparison in the theory files, not its raw reading.
- A subagent shares this machine's network. If the network is blocked, so is the agent; then check the environment's network settings.

## Reporting
- Theory files are written in English. Reports to the user are in Russian: concise, with hypotheses marked by %, ending with an evaluation of the ideas and the next moves.
- Commit with the attribution lines the session provides, push the working branch, and keep the open pull request's description current.
