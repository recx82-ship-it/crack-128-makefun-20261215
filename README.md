# crack-128-makefun-20261215

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/recx82-ship-it/crack-128-makefun-20261215/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/recx82-ship-it/crack-128-makefun-20261215/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A pure-Python prime factorer for batches of up to 128 integers below 2^62, built for make.fun's "Crack 128 Big Numbers: Fastest Python Factorer" bounty ($2 pot, top 3). Least CPU time among entries that pass every hidden case wins, so the program is ordered cheapest-test-first: one gcd against the primorial of the primes below 1000 strips all small factors at once, a size shortcut and a perfect-square check dispose of easy remainders, deterministic Miller-Rabin (the seven bases that decide every n below 2^64, fewer for smaller n) settles primality, a few Fermat steps catch close factor pairs, and Pollard's rho with Brent's cycle search splits the rest — batched across numbers by running one rho sequence modulo the product of several pending composites, so each big-integer step advances them all.

## Run it

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

On the grader it reads the case from `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR`) and writes `/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`): line 1 is N, then N integers, and the output is one line of space-separated prime factors per integer, non-decreasing.

---

<sub>Entered on [make.fun](https://make.fun/?ref=17s3abg9&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
