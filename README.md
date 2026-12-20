[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/tungviperls-rgb/futoshiki-blitz-v5/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/tungviperls-rgb/futoshiki-blitz-v5/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

# Futoshiki Blitz

Fast Futoshiki solver in pure Python (standard library only).

Each cell keeps a bitmask candidate domain. Propagation combines
singleton elimination across row/column peers, inequality bound pruning
(`a < b` removes values `>= max(b)` from `a` and `<= min(a)` from `b`),
and hidden singles rescanned only in rows/columns that changed since the
last scan. Search branches on the smallest domain (MRV, tie-broken by
inequality degree) and tries values middle-out, which suits
inequality-heavy grids. Branch state is a copied list of small ints, so
the hot loop does no trail bookkeeping or allocation-heavy work.

## Input / output

First integer `T` is the number of puzzles. Each puzzle is `N K`
(`4 <= N <= 8`), then `N` rows of `N` integers (`0` = empty, `1..N` =
given), then `K` lines `r1 c1 r2 c2` (0-indexed) meaning
`grid[r1][c1] < grid[r2][c2]`. For every puzzle the solution grid is
printed as `N` lines of space-separated values.

## Run

```sh
python3 main.py < input.txt > output.txt
```

If `/input` contains `*.in` files, each one is solved into the matching
`/output/<id>.out` file instead; with no input files present the batch is
read from stdin and written to stdout as above.
