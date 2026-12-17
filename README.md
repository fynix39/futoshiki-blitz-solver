# Futoshiki Blitz Solver

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/fynix39/futoshiki-blitz-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/fynix39/futoshiki-blitz-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A fast Futoshiki solver in a single Python file (`main.py`, standard
library only), written for the make.fun bounty above. Each run reads a
batch of puzzles (grid sizes 4–8, givens plus `<` inequalities between
neighbouring cells) from the one file in the input directory
(`MAKEFUN_INPUT_DIR`, default `/input`) and writes the solved grids to
the matching `.out` file in the output directory (`MAKEFUN_OUTPUT_DIR`,
default `/output`). Run by hand with no input file present, it falls
back to stdin/stdout:

```sh
python3 main.py < sample.txt
```

## How it works

- **Bitmask domains.** Every cell keeps its remaining candidate values
  as a small bitmask; lookup tables give each mask's smallest/largest
  value and population count.
- **Queue-driven propagation.** When a domain shrinks, the cell is
  queued: a decided cell removes its value from its row and column,
  and each inequality `a < b` trims `a` below `b`'s largest remaining
  value and `b` above `a`'s smallest, so bounds travel through empty
  cells and along inequality chains.
- **Hidden singles.** Rows and columns touched since the last sweep
  are checked for a value that fits in only one cell of the unit;
  such assignments feed back into the queue. This was the single
  biggest speedup in testing, cutting search nodes by more than 10×
  on hard minimal-clue 8×8 puzzles.
- **MRV search.** Branching picks the undecided cell with the fewest
  candidates, breaking ties toward the cell taking part in the most
  inequalities, and tries values in ascending order on a copied domain
  list (at most 64 small ints).

The solver is deterministic: no randomness, clock, or environment
input beyond the input/output directory variables.

## License

MIT — see [LICENSE](LICENSE).
