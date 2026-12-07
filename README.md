# Rubik's Cube Solver

[![make.fun · rubiks-cube-solver-01-run-20261206](https://make.fun/badge/rubiks-cube-solver-01-run-20261206.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261206?utm_source=github&utm_medium=readme&utm_campaign=rubiks-cube-solver-01-run-20261206)
[![rank](https://make.fun/badge/rubiks-cube-solver-01-run-20261206/Lethang03/rubiks-cube-solver-20261206-makefun/rank.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261206/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=rubiks-cube-solver-01-run-20261206)
[![reward](https://make.fun/badge/rubiks-cube-solver-01-run-20261206/Lethang03/rubiks-cube-solver-20261206-makefun/reward.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261206?utm_source=github&utm_medium=readme&utm_campaign=rubiks-cube-solver-01-run-20261206)

A Rubik's Cube solver for the
[make.fun rubiks-cube-solver-01-run-20261206 bounty](https://make.fun/bounty/rubiks-cube-solver-01-run-20261206):
one program answers a set of 10 scrambled 3x3x3 cubes in a single run,
each with as short a move string as it can find in the half-turn metric
(U, U2 and U' each count one move).

## How it works

Herbert Kociemba's two-phase algorithm, implemented from scratch in pure
TypeScript with no dependencies:

- **Phase 1** drives the cube into the subgroup H (every corner and edge
  oriented, the four middle-slice edges back in the middle slice), guided
  by exact pruning tables over the (twist, flip), (slice, twist) and
  (slice, flip) coordinate pairs.
- **Phase 2** solves inside H, guided by pruning tables over the corner
  and edge permutation coordinates with parity.
- Both phases are depth-first iterative deepening (IDA*). The search is
  repeated over all **24 whole-cube rotations**, since two-phase search is
  not rotation-invariant: the same cube seen from another side searches a
  different tree and can yield a shorter solution. Every candidate is
  replayed on the original cube before it is accepted.

## The wall-clock fix

The same solver, entered in the previous run, was rejected in final
grading: it budgeted **nodes only** (3,000,000 for the identity rotation,
740,000 for each other rotation) and never looked at the clock, so on the
harder final set it overran the 60 s wall and the grading run timed out.
This entry budgets in two layers:

1. **By work (primary, and what keeps two runs byte-identical):** every
   search attempt has a fixed node budget — 1,000,000 nodes for the
   identity rotation, 400,000 for each of the other 23 — and no attempt
   ever widens its length cap or budget, so the nodes a set can spend are
   capped no matter what the cubes look like (at most ~102M nodes, about
   10 s wall on the machine it was built on).
2. **By the clock (safety net only):** a global deadline of 45 s from
   program start, checked every 1,024 search nodes. If a much slower
   machine ever reaches it, all search stops at once and the best verified
   solution found so far is returned for every cube.

The run is split into two passes so no cube is ever left behind. **Pass 1**
secures a verified answer for every cube (identity rotation, plus a bounded
rescue over the other rotations and a wider length cap if the identity
finds nothing) and writes it out at once. **Pass 2** then improves each
cube over the remaining 23 rotations, one cube at a time, each with its own
slice of the time left, rewriting a file only when a strictly shorter
verified solution turns up.

## Run it

Node 22 runs `node /bot/main.ts`: TypeScript source only, nothing
installed. Outside the grader, `MAKEFUN_INPUT_DIR` and
`MAKEFUN_OUTPUT_DIR` stand in for `/input` and `/output`:

```sh
mkdir -p out && MAKEFUN_INPUT_DIR=practice/input MAKEFUN_OUTPUT_DIR=out node main.ts
```

## Files

- `main.ts` — the entrypoint: two-pass driver, budgets, deadlines, I/O.
- `solver.ts` — the two-phase search, pruning tables and rotations.
- `cube.ts` — the cubie-model cube, facelet strings and move names.

## License

MIT — see [LICENSE](LICENSE).
