# Rubik solver v8 — symmetry-reduced two-phase search

[![make.fun · rubiks-cube-solver-01-run-20261206](https://make.fun/badge/rubiks-cube-solver-01-run-20261206.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261206?utm_source=github&utm_medium=readme&utm_campaign=rubiks-cube-solver-01-run-20261206)
[![rank](https://make.fun/badge/rubiks-cube-solver-01-run-20261206/mazireal/rubiks-cube-solver-20261206-v8/rank.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261206/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=rubiks-cube-solver-01-run-20261206)
[![reward](https://make.fun/badge/rubiks-cube-solver-01-run-20261206/mazireal/rubiks-cube-solver-20261206-v8/reward.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261206?utm_source=github&utm_medium=readme&utm_campaign=rubiks-cube-solver-01-run-20261206)

A Rubik's Cube solver for the make.fun bounty "Build the best Rubik's
Cube solver, 6 December 2026". It answers each of the 10 instances in
a set with a short move sequence in the half-turn metric.

## Design

- C core (`solver.c`) compiled to WebAssembly (`solver.wasm`), driven
  by `main.ts` under Node 22.
- All move tables, symmetry tables and pruning tables are derived at
  startup from a 3D sticker model of the cube; no table data ships in
  the repository.
- Phase 1 enumerates subgroup endpoints by increasing depth over the
  coordinates (twist, flip, slice). Lower bounds come from three pair
  pruning tables whose first coordinate is reduced by the 16 cube
  symmetries that preserve the UD axis, with conjugated lookup of the
  second coordinate, plus a pattern database holding exact phase-1
  distances for symmetry-canonical (twist, flip, slice) states within
  depth 8 of the subgroup. (The flip coordinate has no symmetry
  action of its own, so the flip/slice table and the pattern database
  canonicalize the pair/triple jointly.)
- Endpoints of each depth are buffered and their phase-2 searches run
  in order of increasing phase-2 lower bound, so incumbents improve
  early and prune the remaining enumeration.
- The search runs in six frames (three axes, normal and inverse),
  each also with single phase-2 premoves (and depth-2 premoves on
  the UD frame), under a shared node budget split across cubes in
  two passes weighted by remaining headroom. Budgeting is by node
  count only, never by the clock, so repeated executions write
  identical bytes.
- Every candidate solution is verified by replaying its moves on the
  original cube before it is accepted.

## Build

    clang --target=wasm32 -O3 -nostdlib -fno-builtin \
      -Wl,--no-entry -Wl,--export=init -Wl,--export=solveAll \
      -Wl,--export=inputPtr -Wl,--export=outputPtr \
      -Wl,--export=getNodes -Wl,--export-memory \
      -Wl,--initial-memory=402653184 -Wl,--max-memory=536870912 \
      -Wl,-z,stack-size=1048576 -o solver.wasm solver.c

## Test

    node cli/makefun.mjs grade-local --kit <kit-dir> --bot <this-dir> --driver process --json
