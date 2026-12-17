# Futoshiki Blitz: Fastest Inequality Grid Solver

![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)
![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Chapo1245/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989-chapo124574/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Chapo1245/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989-chapo124574/reward.svg)

Entry for [Futoshiki Blitz: Fastest Inequality Grid Solver](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989).

`main.py` (Python 3 standard library only) reads a batch of Futoshiki
puzzles from `/input/<id>.in` and writes the solved grids to
`/output/<id>.out`. Run by hand, it also reads standard input and prints
the grids.

## Method

- Bitmask domain per cell, seeded with static bounds from the longest
  inequality chains in the constraint DAG.
- Queue-driven propagation: singleton values leave their row/column
  peers; each inequality trims both endpoints' bounds, so bounds travel
  through empty cells.
- Hidden singles are assigned in every row/column, rescanning only units
  that contain a changed cell.
- Branching on the minimum-remaining-values cell (ties by inequality
  degree), trying values largest first.

## Local timing

Measured on the kit's public examples and on self-generated minimal-clue
puzzles (unique solution, no removable clue), in-process solver time:

- practice file (31 mixed puzzles): about 9-10 ms per run
- edges file (9 puzzles): about 2 ms per run
- 30 self-generated minimal puzzles (mostly 8x8): about 10 ms per run

All public examples match the kit reference outputs exactly.
