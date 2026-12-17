# Divisor Sum Sprint: Fastest Python

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/lixiong8703/divisor-sum-sprint-dec17/rank.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/lixiong8703/divisor-sum-sprint-dec17/reward.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

`main.py` reads N (1..128) and N integers X (2 <= X <= 2^62 - 1) from
`/input/<id>.in` and writes sigma(X), the sum of all positive divisors
of X, one per line to `/output/<id>.out`. Exact integer arithmetic
throughout, so divisor sums past 2^64 stay exact. Standard input is
accepted as a fallback for local testing.

## How it is fast

Least CPU time wins among entries that pass every hidden test, so the
pipeline spends its budget where the hidden tests spend theirs —
semiprimes with both factors above 2^28 — and keeps everything else
nearly free:

- **Primorial-gcd stripping.** Small prime factors below 1000 are
  removed with two gcds against primorial chunks (C speed); the Python
  trial-division loop only runs over a chunk that actually divides.
- **Baillie-PSW primality.** Strong Miller-Rabin base 2 plus a strong
  Lucas test (Selfridge parameters), proven deterministic below 2^64,
  so strong-pseudoprime and Carmichael traps are judged composite.
- **Squares and close primes.** Perfect squares split by exact integer
  square root (never float), and a short Fermat scan catches products
  of two close primes before rho would burn tens of thousands of steps.
- **Packed Pollard p-1.** One `pow()` over the CRT product of four
  moduli splits every lane whose prime factor p has p-1 dividing
  lcm(1..B). B adapts to the lane count, so easy lanes never burn more
  than the rho run they might save. Measured on hard semiprimes,
  B = 1024/2048/4096/8192 splits about 15/21/27/31 percent of lanes.
- **Packed Pollard-Brent rho.** Four lanes share one x^2 + c sequence
  encoded modulo their product; a batched gcd every 128 steps exposes
  whichever lane collides first, that lane leaves, and survivors keep
  their place in the sequence under the shrunken modulus. Deterministic
  restart constants handle the x^2 + 1 trap numbers, and repeated
  inputs are answered from a cache.

## Measured locally

Python 3.12 on a shared cloud CPU (the grader runs Python 3.13);
official examples byte-exact, wall time including interpreter start:
ex1 0.066s, ex2-edges 0.079s, p1-practice 0.079s, p2-full 0.084s —
against a 1.4s per-test cap. A synthetic hidden-like batch of 128
(7 semiprimes with both factors above 2^28, primes, smooth and mixed
numbers) takes about 0.11s of CPU; 128 primes near 2^62 take 0.010s.
Self-tests cross-check naive sigma for every value up to 3000,
formula answers for constructed semiprimes, prime powers, smooth
abundant numbers, Carmichael numbers and published strong
pseudoprimes, and two-run byte identity on the official examples.

## License

MIT, see `LICENSE`.
