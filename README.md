# futoshiki-blitz-346

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/chuen4802-rgb/futoshiki-blitz-346/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/chuen4802-rgb/futoshiki-blitz-346/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Fast Futoshiki solver for batches of up to 32 puzzles (N = 4..8):
fill each grid with 1..N so every row and column holds each number
once, givens are kept, and every inequality `grid[r1][c1] < grid[r2][c2]`
(0-based indices) holds.

## Algorithm

Each cell's possible values are a bitmask. A queue-driven propagation
runs three deductions to a fixed point, tracking exactly what changed
about each cell (became a single value / largest value dropped /
smallest value rose) so only the deductions that change can trigger
are run:

- a settled cell removes its value from every row/column peer;
- an inequality `a < b` trims `a` below `b`'s largest remaining value
  and `b` above `a`'s smallest remaining value — full arc consistency
  for `<`, chained through empty cells so bounds travel along
  inequality chains;
- hidden singles: in any row/column touched since the last check, a
  value that fits in exactly one cell is placed there.

Longest inequality chains seed each cell's initial bounds. Search
then branches on the unsettled cell with the fewest remaining values
(MRV, ties by inequality degree), copying the domain list. Mask
tables (largest value, popcount, below/above bound masks) and cached
per-size peer/unit structure keep the inner loop lean. Pure standard
library, deterministic.

## Run

Grading mode: reads the single batch file in `$MAKEFUN_INPUT_DIR`
(default `/input`) and writes the solved grids to the matching `.out`
file in `$MAKEFUN_OUTPUT_DIR` (default `/output`).

Local mode: with no input file present it reads the batch from stdin
and writes the grids to stdout:

```sh
python3 -P -s main.py < sample.txt
```

Input: line 1 is `T`; each puzzle is `N K`, then N lines of givens
(0 = empty), then K lines `r1 c1 r2 c2`. Output: each solved grid as
N lines of space-separated numbers, in input order.
