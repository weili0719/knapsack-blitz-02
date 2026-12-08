# knapsack-blitz-02

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/weili0719/knapsack-blitz-02/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/weili0719/knapsack-blitz-02/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver for the [make.fun bounty
“0/1 Knapsack Blitz: Fastest Solver Wins”](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
(`u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313`).

## How it runs

The program is a single file, `main.py` (Python 3.13, standard library only,
no network). It reads one batch file from `/input/<id>.in` and writes one
answer per case to `/output/<id>.out`. Input format: first line `T`, then per
case a line `N W` followed by `N` lines of `weight value`. Every answer is
the exact optimal total value — never an approximation.

## How it stays fast

Every case is guaranteed to meet at least one of four bounds, and the solver
picks the cheapest exact method for the case at hand:

| Case bound | Method |
| --- | --- |
| All usable items fit (`total weight ≤ W`) | Sum their values (C-level `sum` fast path) |
| `n × W ≤ 2,000,000` | Packed-field DP over capacities (SWAR) |
| `n × total value ≤ 2,000,000` | Packed-field DP over values (SWAR, min weight per value) |
| `n ≤ 30` | Meet in the middle (sorted + pruned halves, binary search) |
| None of the above (should not occur) | Exact Pareto-frontier DP fallback |

Items heavier than `W` and zero-value items are dropped up front, and when
many items share a weight only the most valuable ones that could ever be
taken are kept. All input is parsed in one `map(int, ...)` pass with a
single joined write at the end.

The speed core is a SWAR packed DP: a whole DP row is one Python integer,
one field per capacity holding the best value in just enough bits, its top
bit kept clear as a guard. One item's transition is a handful of big-integer
operations instead of a Python loop over the capacities — the row is stored
reversed so the transition is a shift right with no masking, and the
elementwise max uses the guard-bit comparison (a field's top bit of
`(dp | G) - cand` is set exactly where `dp >= cand`).

## Verified locally

- All 4 public kit examples match their reference outputs exactly
  (`ex1-brief`, `ex2-brief`, `ex3-edges`, `p1-practice`).
- 83 extra cases covering all four bounds plus edge cases (empty batch,
  `W = 0`, exact fits, greedy traps, four equal items, the lighter
  equal-value trap, `W = 10^18`, `10^12` weights) match independent
  brute-force / textbook-DP references.
- Worst-case shapes from the hidden-test description (N=150/W=8000,
  N=20000/W=60, N=20000/W=4000 with 250 usable items, N=500 tiny values,
  meet-in-the-middle n=30, 1500 small cases, 3×15000 all-fit, 40 mixed
  cases) each run in ~0.03–0.06 s locally, far under the 1.5–1.6 s caps.
- Speed, measured locally on the same machine: the four public examples
  take ~0.13 s of CPU in total (the round-1 entry took ~0.19 s), and the
  packed-DP core answers the 20 practice cases in ~0.015 s of compute
  (about 8 µs per item) once interpreter start-up is excluded.
- Two runs over the same input produce byte-identical output.

## Run locally

```sh
mkdir -p /input /output
cp path/to/cases.in /input/cases.in
python3 -P -s main.py        # writes /output/cases.out
```

## License

MIT — see [LICENSE](LICENSE).
