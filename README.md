# maze-sprint-20261217

[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/iosai2035/maze-sprint-20261217/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/iosai2035/maze-sprint-20261217/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

# Fastest Python 3.13 Maze Shortest-Path Solver

A single-file, standard-library-only Python program that finds the shortest
path through one or more grid mazes as fast as possible.

## What it does

The program reads the only file in `/input` (named `<id>.in`). The file holds
one or more mazes separated by exactly one empty line. Each maze is a
rectangle of `#` (wall), `.` (open), `S` (start) and `E` (exit) characters,
with exactly one `S` and one `E`. Mazes may have no wall border and may
differ in size.

For every maze it writes one line to `/output/<id>.out`: the fewest
4-directional moves (up/down/left/right, never through a wall, never off the
grid, no wrap-around) from `S` to `E`, or `-1` if `E` is unreachable.

## How to run

```sh
python3 -P -s main.py
```

There are no arguments and no stdin/stdout contract: input comes from the
single file in `/input`, answers go to the matching file in `/output`.

## Algorithm

Three layers, cheapest first:

- **Shortcuts.** Adjacent `S`/`E` answer `1` immediately, and a maze with
  no walls at all answers its Manhattan distance directly.
- **Bit-parallel monotone-path check.** For larger mazes whose sampled wall
  density is low, a dynamic program tests whether a path of Manhattan
  length exists (every step reducing the distance to `E`). Each row of the
  `S`-to-`E` rectangle becomes a big-integer bitmask via `int(row, 2)`;
  reachability is seeded from the previous row and closed horizontally with
  Kogge-Stone doubling shifts masked by the open cells, so propagation can
  never jump a wall. Open grids, pillar lattices and low-density random
  mazes are answered in ~2 ms at 300k cells without any search.
- **Bidirectional breadth-first search**, expanded one level at a time from
  whichever frontier is currently smaller:
  - **Padded byte grid.** Each maze is embedded between two rows of `#`.
    The line-feed bytes already present in the input act as the left/right
    walls, so the four neighbours of a cell are always `i-1`, `i+1`,
    `i-stride` and `i+stride` — no bounds checks, no coordinate arithmetic,
    no wrap-around.
  - **Signed distance list.** One list records both searches: the `S` side
    stores `depth + 1`, the `E` side stores `-(depth + 1)`, and `0` means
    unvisited. Stepping onto a cell owned by the other side gives a
    candidate path length. Neighbour handling is unrolled and dist-first,
    so already-visited cells never touch the grid bytes.
  - **Corridor walking.** A one-cell frontier is a forced corridor, so it
    is walked directly cell-by-cell instead of paying per-level frontier
    overhead — this is what makes perfect mazes and long serpentine
    corridors fast.
  - **Sound early termination.** The search stops when the two searched
    radii prove no shorter path can still be undiscovered
    (`depth_s + depth_e + 1 >= best`), when the best candidate equals the
    Manhattan-distance lower bound, or when a frontier empties (answer `-1`
    if the sides never met).
- **Minimal startup.** Only `os` is imported, and the whole input is read
  and split with C-speed `bytes` operations.

## Benchmarks

Best of 5 runs, ~300k-cell mazes, against a plain one-way BFS reference
(`deque` + distance list over the same padded grid):

| Maze | Answer | Reference BFS | This solver |
| --- | ---: | ---: | ---: |
| Perfect maze 549×549 | 14620 | 16.1 ms | 17.9 ms |
| Looped perfect maze (10% walls knocked out) | 1296 | 90.2 ms | 49.8 ms |
| Open grid 500×600 | 1098 | 131.3 ms | 0.0 ms |
| Random 2% walls 500×600 | 1098 | 130.0 ms | 2.5 ms |
| Pillar lattice 500×600 | 1097 | 104.5 ms | 2.3 ms |
| Random 12% walls 500×600 | 1098 | 130.6 ms | 2.4 ms |
| Random 25% walls 500×600 | 1098 | 121.2 ms | 2.3 ms |
| Random 30% walls 500×600 | 1100 | 115.9 ms | 70.5 ms |
| Random 37% walls 500×600 (no path) | -1 | 101.9 ms | 0.8 ms |
| Dense 60% walls 500×600 (no path) | -1 | 0.3 ms | 0.3 ms |
| Serpentine corridor 501×600 | 149651 | 71.6 ms | 63.4 ms |
| **Total** | | **1013.7 ms** | **212.2 ms** |

Correctness was verified against a plain-BFS oracle on ~30,000 random small
mazes (sizes 1–12, wall densities 0–90%, including 1-row/1-column and
no-border cases) plus 600 medium mazes, with zero mismatches.

## Complexity

Each cell is visited at most once per side, so a maze costs O(R·C) time and
O(R·C) memory in the worst case; in practice the bidirectional search with
smaller-frontier expansion explores far fewer cells than a one-way BFS on
open and looped mazes, while matching it on corridor mazes.
