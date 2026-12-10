# 0/1 Knapsack Blitz — exact solver

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/bmbngn/makefun-knapsack/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/bmbngn/makefun-knapsack/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Entry for the [make.fun](https://make.fun) bounty "0/1 Knapsack Blitz:
Fastest Solver Wins" — exact 0/1 knapsack in pure Python 3.13 (standard
library only), ranked by least CPU time among entries that pass every
hidden case.

`main.py` reads the batch from `/input/<id>.in` and writes one exact
optimum per case to `/output/<id>.out`. Per case it picks the cheapest
exact method for the case's shape:

- **LP core reduction** — reduced-cost fixing against the greedy
  incumbent shrinks most large cases to a small core before any DP.
- **SWAR DP over capacities / over values** — the whole DP table is
  packed into lanes of one big integer; each item is a shift, an add and
  a lane-wise max, all in C bigint code.
- **Branch and bound** with a fractional-knapsack bound, run first with
  a node budget when the DP/MITM estimate is expensive.
- **Meet in the middle** with packed `(weight << 36) | value` subsets
  and a Pareto frontier, as the fallback for n ≤ 34.
- All-fit cases, unusable/zero-value filtering, and a per-weight top-k
  reduction for many items with tiny capacity.

Verified against brute force on hundreds of random small cases, against
textbook DP on larger capacity/value cases, and on the kit's public
examples (including the 20-case practice test).
