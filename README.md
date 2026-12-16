# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/YTXOXTY/factor-128-python/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/YTXOXTY/factor-128-python/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors up to 128 integers below 2^62 into primes in pure Python
(standard library only), least CPU time wins. `main.py` reads the
single input file in `$MAKEFUN_INPUT_DIR` (default `/input`) and
writes one line per input to the matching `.out` file in
`$MAKEFUN_OUTPUT_DIR` (default `/output`): prime factors in
non-decreasing order, with multiplicity, separated by single spaces.

## Method

Per distinct input value (results are memoised, so repeats and
repeated sub-factors are factored once):

1. **Small factors.** The factor 2 is stripped by trailing zeros.
   Odd prime factors below 1000 are stripped in five chunks: one
   `gcd` against each chunk's product decides whether that chunk
   needs scanning at all, so a prime input costs five gcds instead
   of 167 trial divisions.
2. **Prime powers.** A perfect square is split by integer square
   root and a perfect cube by a float cube root verified exactly,
   so squares/cubes of large primes never reach rho.
3. **Primality.** Deterministic Miller-Rabin: bases (2, 7, 61)
   below 2^32, and the seven bases known to decide every integer
   below 2^64 above that. Strong pseudoprimes to small base sets
   and Carmichael numbers are still reported composite.
4. **Splitting.** Pollard's rho in Brent's form: the anchor
   teleports at doubling block sizes, a cheap advance phase (no
   product accumulation) precedes each detection phase, and
   differences against the anchor are accumulated into a product
   whose gcd with n is taken every 128 steps. Inner loops are
   unrolled and the product is reduced modulo n every four steps.
   If one sub-block's product captures both factors at once
   (gcd == n), that sub-block is replayed step by step to isolate
   a proper factor; a polynomial that runs far past its expected
   collision time is restarted with a different constant. The
   polynomial constant and start are derived deterministically
   from n, so repeated runs write identical bytes.

Variants benchmarked locally and rejected: plain trial division
by all primes below 1000 (slower on prime-heavy inputs), Floyd
cycle search, teleport-only Brent with other growth/advance
ratios, gcd batch sizes 64/256/512, and batch (product-modulus /
CRT) rho across numbers — Python's schoolbook big-int
multiplication makes a step modulo the product of k numbers cost
about as much as k individual steps, so batching does not pay.

## License

MIT, see `LICENSE`.
