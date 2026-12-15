# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/joyrichh/makefun-u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/joyrichh/makefun-u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty [Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb): factor up to 128 integers below 2^62, prime factors non-decreasing, as fast as possible in pure Python.

## How it wins time

- **Small factors** are stripped with gcd against primorial chunks — one C gcd per chunk instead of 168 trial divisions.
- **Primality** is deterministic Miller-Rabin for < 2^64 (known 7-base set), with `pow()` doing the work in C.
- **Perfect squares** exit via `math.isqrt`.
- **Pollard p-1 stage 1** (B = 10000) runs batched modulo the product of a group of composite cores: one C `pow()` per exponent chunk, chunked so a factor is isolated as soon as only one prime's p-1 turns smooth.
- **Batch Pollard-Brent rho** modulo the product of a group of cores: one sequence `y = (y^2 + c) mod (prod of cores)` evolves componentwise modulo every core at once (CRT), so one Python loop iteration does the rho work of the whole group; a collision modulo any prime factor of any core makes `gcd(q, product) > 1`. Brent anchor/phase state is preserved across extractions, so the birthday search never restarts.
- Identical cores/numbers are memoized; I/O is a single read and a single join.

## Run it

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

Grader form: reads `/input/<id>.in` (line 1: N, then N integers) and writes `/output/<id>.out`. With no `/input` files it reads stdin and writes stdout.

---

<sub>Entered on [make.fun](https://make.fun/?ref=tyaaecq3&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
