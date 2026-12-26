# Sliding 15-Puzzle Blitz: Fastest Solver

![make.fun](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)
![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/zetinhere/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/zetinhere/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/reward.svg)

Entry for the [make.fun](https://make.fun) bounty
"Sliding 15-Puzzle Blitz: Fastest Solver": for each 4x4 sliding
15-puzzle board in the input file, output the minimum number of
single-tile slides that solves it, as fast as possible.

## Approach

Exact A* search over packed 64-bit boards, guided by additive
pattern databases. The 15 tiles are divided three different ways
into three groups of five; for each group a table worked out
beforehand (retrograde search over placements of the group's five
tiles) gives the fewest moves of those tiles that bring them home.
The search bound is the largest, over the three divisions, of the
sum of the three group values. That bound never overshoots the true
number of moves, and the search stops only when the goal board is
taken from the frontier, so each answer is proven optimal by the
search itself.

Tables are kept in `tables.txt` (lzma-compressed, base64 text);
two groups are mirror images of a stored group and reuse its table
with mirrored positions, so seven tables cover nine groups.

## Run

`main.py` reads the single file in `/input` (or
`$MAKEFUN_INPUT_DIR`) and writes one answer per board to `/output`
(or `$MAKEFUN_OUTPUT_DIR`), Python 3.13 standard library only.

## License

MIT, see `LICENSE`.
