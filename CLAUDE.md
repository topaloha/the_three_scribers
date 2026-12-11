# CLAUDE.md — working on the Theory of Distinction

**Context.** This is a research project in pure mathematics: number theory (modular curves, elliptic curves and abelian surfaces, L-functions, Maass forms, quaternion algebras, class fields) and the arithmetic of one-parameter flows. A separate, clearly labelled layer compares a few angles with published particle-physics mixing data. The work is computations with PARI/GP, sympy and mpmath, and writing them up. Nothing in it is sensitive.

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
- The Object (the user's): read OBJECT.md, its passport, in full before any work on it. It is not in this repo yet (last known version v1.19n, 11-23, in a claude.ai chat): ask the user for it. The Object has two rooms, the quark room 14 and the lepton room 33; never read lepton quantities off room 14 (DEAD 12-11).

## Delegating: two agents
- The main session thinks: it decides what to compute, freezes predictions, judges results and writes the theory. Two agents do the legwork.
- `webresearcher` (`.claude/agents/webresearcher.md`, pinned to Sonnet 4.6) handles every web lookup: papers, definitions, constants, data tables.
  - Give it one precise question per call, and run independent questions in parallel.
  - It returns facts with sources. Compare them with our own computation, and record the comparison in the theory files, not its raw reading.
- `worker` (`.claude/agents/worker.md`, pinned to Sonnet 5.5) handles bounded tasks: running or writing checks, scans, reproductions, table audits, corpus searches.
  - Freeze the prediction before you hand out a test. The worker computes; the main session judges and records.
- The models are pinned in the agent files. Do not pass a `model` parameter when calling these agents, because a per-call parameter overrides the pin.
- Agent files are read when a session starts. One added mid-session becomes available in the next session.

## Network in cloud sessions
- Outbound HTTPS goes through the session proxy (`HTTPS_PROXY`, with the CA bundle preset). `curl` and Python `requests` reach every host the environment allows; the network is currently unrestricted. WebSearch works too, because it runs on Anthropic's side.
- WebFetch is the exception. It connects directly and reaches only hosts the container's DNS resolves (package registries, GitHub, Anthropic).
  - For arXiv, LMFDB and journals it fails with `getaddrinfo ENOTFOUND`. That is not a network outage.
  - Instead, use `curl -sSL` to download into `literature/raw/<topic>/`, then read the local copy: `pdftotext -layout` for PDFs, `pandoc -f html -t plain` for HTML.
- Agents share this machine's network, so a host the proxy blocks is blocked for them too.

## Reporting
- Theory files are written in English. Reports to the user are in Russian: concise, with hypotheses marked by %, ending with an evaluation of the ideas and the next moves.
- Commit with the attribution lines the session provides, push the working branch, and keep the open pull request's description current.
