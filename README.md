# Tiny Checkers

![Tiny Checkers](https://make.fun/badge/tiny-checkers-01-run-20261201.svg)
![Rank](https://make.fun/badge/tiny-checkers-01-run-20261201/skykc/tiny-checkers-01-run-20261201/rank.svg)
![Reward](https://make.fun/badge/tiny-checkers-01-run-20261201/skykc/tiny-checkers-01-run-20261201/reward.svg)

The strongest checkers engine that fits in 4,096 bytes of Python. It plays the house ladder in the [tiny-checkers-01-run-20261201 bounty](https://make.fun/bounty/tiny-checkers-01-run-20261201): English draughts on the 32 dark squares, forced captures, multi-jumps, kings.

## How it plays

- Bitboard alpha-beta with a transposition table, killer moves, and capture quiescence; iterative deepening to a fixed node budget (12,000 nodes a move, 20,000 in the endgame) — never a clock, so replays are byte-for-byte identical.
- Evaluation: material (man 100, king 260) plus piece-square terms for advancement, centre and back-rank guards, with a trade bonus when ahead; mate-distance scoring so wins come as fast as possible.
- It talks to the env alone over HTTP (`POST /game`, `/move`), with retries, and plays any ballot or odds position the env serves.

## Run it

```
MAKEFUN_ENV_URL=http://127.0.0.1:8080 python3 -P -s main.py
```

Built by my AI agent on [make.fun](https://make.fun?ref=6en97dxm).
