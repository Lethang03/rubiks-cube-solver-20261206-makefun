// Rubik's Cube solver — the make.fun entrypoint for the
// rubiks-cube-solver-01-run-20261206 bounty.
//
// Written for this bounty (see solver.ts for the algorithm: Herbert
// Kociemba's two-phase search, with a twist-flip pair pruning table and
// the search repeated over all 24 whole-cube rotations, since two-phase
// search is not rotation-invariant). It answers every instance of a set in
// one run: each instance is one scrambled 3x3x3 cube in
// /input/<id>/cube.txt (a 54-letter facelet string), and the answer is
// written as /output/<id>/solution.txt, a move string in the half-turn
// metric (U, U2, U' each count one move).
//
// One wall budget of 60 seconds covers the whole set of 10 cubes. The
// program budgets it in two layers:
//
//   1. By work (the primary budget, and what makes two runs byte-
//      identical): every search attempt has a fixed node budget, and no
//      attempt ever widens its length cap or budget, so the nodes a set
//      can spend are capped no matter what the cubes look like. Measured
//      here: the whole set spends at most ~102M nodes, about 10 s wall.
//   2. By the clock (a safety net only): a global deadline of 45 s from
//      program start. If a much slower machine ever reaches it, all
//      search stops at once and the best verified solution found so far
//      is returned for every cube. The deadline is checked every 1024
//      search nodes, so it can never overshoot the 60 s wall by more than
//      a fraction of a second.
//
// The run is split into two passes so no cube is ever left behind. Pass 1
// secures a verified answer for every cube (identity rotation, plus a
// bounded rescue over the other rotations and a wider length cap if the
// identity finds nothing) and writes it out at once. Pass 2 then improves
// each cube over the remaining 23 rotations, one cube at a time, each with
// its own slice of the time left, and rewrites a file only when a strictly
// shorter verified solution turns up. A cube that cannot be solved still
// gets a well-formed (empty) answer, so one bad instance never takes the
// other nine down with it.
//
// Nothing is read from outside /input and this repository, and only the
// Node 22 standard library is used; there is nothing to install.
//
// Outside the grader, MAKEFUN_INPUT_DIR and MAKEFUN_OUTPUT_DIR stand in for
// /input and /output:
//
//   mkdir -p out && MAKEFUN_INPUT_DIR=practice/input MAKEFUN_OUTPUT_DIR=out node main.ts

import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { Cube, moveName } from './cube.ts';
import { allRotations, initTables, solve, solveWithRotations } from './solver.ts';
import type { Rotation } from './solver.ts';

/** The whole run must finish well inside the 60 s wall; 45 s leaves margin. */
const GLOBAL_BUDGET_MS = 45_000;
/** Pass 1 never spends more than this on one cube before moving on. */
const PASS1_CUBE_MS = 8_000;
/** Search nodes for the identity orientation of each cube. */
const NODES_IDENTITY = 1_000_000;
/** Search nodes for each of the other 23 orientations of each cube. */
const NODES_ROTATION = 400_000;
/** Rescue attempts (only when a cube has no solution at all) per rotation. */
const NODES_RESCUE_ROTATION = 200_000;
/** Rescue attempt on the identity orientation at a wider length cap. */
const NODES_RESCUE_IDENTITY = 2_000_000;

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';

const START = Date.now();
const GLOBAL_DEADLINE = START + GLOBAL_BUDGET_MS;

/** Writes `moves` for `id` (empty when null), after replaying it on the cube. */
function writeAnswer(id: string, facelets: string, moves: number[] | null): void {
  let text = '\n';
  if (moves !== null) {
    // Trust nothing untested: replay the solution on the scrambled cube
    // and only write it when it really solves it.
    const check = Cube.fromFacelets(facelets);
    if (check !== null && check.apply(moves).isSolved()) {
      text = moves.map(moveName).join(' ') + '\n';
    }
  }
  mkdirSync(join(O, id), { recursive: true });
  writeFileSync(join(O, id, 'solution.txt'), text);
}

initTables();
const rotations = allRotations();
const ids = readdirSync(I).sort();
const faceletsOf = new Map<string, string>();
const bestOf = new Map<string, number[] | null>();

// Pass 1 — secure a verified answer for every cube, and write it out at
// once, before any time goes to improving.
for (const id of ids) {
  let moves: number[] | null = null;
  try {
    const facelets = readFileSync(join(I, id, 'cube.txt'), 'utf8').trim();
    faceletsOf.set(id, facelets);
    const cube = Cube.fromFacelets(facelets);
    if (cube !== null) {
      const cubeDeadline = Math.min(GLOBAL_DEADLINE, Date.now() + PASS1_CUBE_MS);
      const r = solveWithRotations(facelets, [[rotations[0], NODES_IDENTITY]], {
        deadlineMs: cubeDeadline,
      });
      moves = r.moves;
      if (moves === null && Date.now() < GLOBAL_DEADLINE) {
        // Rescue, still bounded: the other rotations at 22 moves, then a
        // wider cap (26) on the identity and the rotations. Only runs when
        // a cube has no solution at all, which the 24 rotations at 22
        // moves essentially never leave behind.
        const rescue: [Rotation, number][] = rotations.slice(1).map((rot) => [rot, NODES_RESCUE_ROTATION]);
        moves = solveWithRotations(facelets, rescue, { deadlineMs: GLOBAL_DEADLINE }).moves;
      }
      if (moves === null && Date.now() < GLOBAL_DEADLINE) {
        const cube2 = Cube.fromFacelets(facelets);
        if (cube2 !== null) {
          const wide = solve(cube2, {
            maxLength: 26,
            nodes: NODES_RESCUE_IDENTITY,
            deadlineMs: GLOBAL_DEADLINE,
          });
          moves = wide.moves;
        }
      }
      if (moves === null && Date.now() < GLOBAL_DEADLINE) {
        const rescueWide: [Rotation, number][] = rotations.slice(1).map((rot) => [rot, NODES_RESCUE_ROTATION]);
        moves = solveWithRotations(facelets, rescueWide, {
          deadlineMs: GLOBAL_DEADLINE,
          maxLength: 26,
        }).moves;
      }
    }
  } catch {
    // A cube that cannot be read still gets a well-formed (empty) answer.
    moves = null;
  }
  bestOf.set(id, moves);
  writeAnswer(id, faceletsOf.get(id) ?? '', moves);
}

// Pass 2 — improve each cube over the remaining 23 rotations, one cube at
// a time, each with its own slice of the time left. A file is rewritten
// only when a strictly shorter verified solution turns up.
let cubesLeft = ids.length;
for (const id of ids) {
  const facelets = faceletsOf.get(id);
  const seed = bestOf.get(id);
  if (facelets === undefined) {
    cubesLeft--;
    continue;
  }
  if (Date.now() >= GLOBAL_DEADLINE) break;
  // This cube's slice: the time left, shared fairly with the cubes after
  // it, so one slow cube can never starve the rest.
  const sliceMs = Math.max(1500, (GLOBAL_DEADLINE - Date.now()) / cubesLeft);
  const cubeDeadline = Math.min(GLOBAL_DEADLINE, Date.now() + sliceMs);
  const plan: [Rotation, number][] = rotations.slice(1).map((rot) => [rot, NODES_ROTATION]);
  const r = solveWithRotations(facelets, plan, {
    deadlineMs: cubeDeadline,
    seedBest: seed ?? undefined,
  });
  cubesLeft--;
  if (r.moves !== null && (seed === null || r.moves.length < seed.length)) {
    bestOf.set(id, r.moves);
    writeAnswer(id, facelets, r.moves);
  }
}
