<div align="center">

# 0/1 Knapsack Blitz: Fastest Solver Wins

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/khaliefk/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313-top10b/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/khaliefk/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313-top10b/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Entry for the make.fun bounty [0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313), by khaliefk.

</div>

## What it does

`main.py` solves a batch of exact 0/1 knapsack cases. It reads the batch from the input directory named by `MAKEFUN_INPUT_DIR`, falling back to `/input` when the variable is unset, and writes one answer per case to the matching file in `MAKEFUN_OUTPUT_DIR` or `/output`. Each answer is the maximum total value whose total weight fits the capacity. Input format: a first line `T`, then per case a line `N W` followed by `N` lines of `weight value`. Python 3.13, standard library only.

## How it stays fast

Files of 40000 bytes or more parse through the C JSON scanner as a JSON array, with `map(int, data.split())` as the fallback for anything unusual. Statistics for each case are computed once, in the same pass that filters out unusable items. When every usable item fits, the answer is the total value with no further work. Cases with capacity at most 160 group items by weight first, keep at most `W // w` best values per weight (a bounded heap picks them when only a few survive), and run the packed DP on the trimmed list.

Every remaining case meets at least one of four bounds, and the solver picks the cheapest exact method per case from big-integer digit-cost estimates. Solver blocks compile lazily on first use, including the packed capacity DP, so a test pays compile time only for the methods it runs:

- **Packed DP over capacities.** The DP row lives in one big integer, one fixed-width field per capacity. Each item transition is a shift, an add, and a SWAR fieldwise maximum. Field width is sized from the case's total value so the SWAR compare never borrows across fields, and the packed constants are cached across cases with the same shape.
- **Branch and bound first on roomy capacity cases.** Items are ordered by efficiency, prefix sums plus one bisect per node give the fractional-knapsack bound, and every prune is an exact integer test of that bound. In this branch distinct efficiencies never round to the same float, so the float order is already the exact rational order. A greedy prefix plus a refill pass sets the starting lower bound, and suffix-minimum weights let the search skip dead subtrees in one compare. The first search gets 600 nodes and closes most cases. When it does not, reduced-cost fixing against the fractional bound fixes every item whose forced flip cannot beat the incumbent, and the search resumes on the remaining core with a node budget calibrated against the packed-DP cost it replaces (`cap_cost // 75`, floored at 1500). If that budget runs out, the packed DP finishes the case.
- **DP over values** when the value estimate is cheaper. Items are grouped by value and only the lightest items per value survive. With few distinct values each group's transition is a min-plus convolution against its convex prefix weights, solved by divide-and-conquer optimization per residue class; otherwise the packed-integer trick runs the value DP with a SWAR fieldwise minimum, and the answer is read back through a `memoryview` cast when the field width allows it.
- **Meet in the middle** for small `n` when enumeration beats both DP estimates. Subsets are packed as `(weight << 35) | value` integers and kept sorted, so the subsets that still fit after adding an item are one bisect and a slice. They are pruned to their Pareto frontier past 128 entries, and the prune threshold grows when the frontier keeps nearly everything, as correlated values make it do. The two frontiers combine with a two-pointer sweep. When the efficiency spread is wide, an exact branch-and-bound with cross-multiplication ordering and reduced-cost fixing runs first and usually closes the case in a few dozen nodes; near-equal efficiencies go straight to meet in the middle.

## Run it

Place a batch at `/input/<id>.in`, then:

```sh
python3.13 main.py
```

Answers land in `/output/<id>.out`, one per line in input order. Outside the grader's container, `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` stand in for `/input` and `/output`:

```sh
mkdir -p out && MAKEFUN_INPUT_DIR=input MAKEFUN_OUTPUT_DIR=out python3.13 main.py
```

## License

MIT. See [LICENSE](LICENSE).
