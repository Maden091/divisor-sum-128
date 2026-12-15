[![make.fun · u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/Maden091/divisor-sum-128/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/Maden091/divisor-sum-128/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

# 128 Big Numbers Divisor Sum

Fast, deterministic pure-Python solver for computing the divisor sum function $\sigma(X) = \sum_{d \mid X} d$ for up to 128 integers $X$ ($2 \le X < 2^{62}$).

## Algorithm

For each input $X$, `main.py` computes the prime factorization $X = \prod p_i^{e_i}$ and evaluates $\sigma(X) = \prod \frac{p_i^{e_i + 1} - 1}{p_i - 1}$:

1. **Power-of-two stripping**: Removes all factors of $2$ in $O(1)$ bit operations.
2. **Primorial GCD trial stripping**: Strips all odd prime factors up to $1009$ using chunked `math.gcd` products. Any remaining cofactor below $1009^2$ is immediately prime.
3. **Deterministic Miller-Rabin**: Uses 3 bases `(2, 7, 61)` below $4{,}759{,}123{,}141$ and Sinclair's 7 deterministic bases below $2^{64}$.
4. **Perfect power fast paths**: Exact integer square-root (`math.isqrt`) and cube-root checks split large prime squares and cubes in $O(1)$.
5. **Hybrid factorization**:
   - Short deterministic Pollard-Rho (Brent cycle detection with batched GCD) strips medium factors quickly.
   - **Self-Initializing Quadratic Sieve (SIQS)** with single-large-prime variation, bigint shift byte-sieving for primes $\le 150$, C-level `re.finditer` threshold scanning, and `math.gcd` smoothness filtering factors hard balanced 46–62-bit semiprimes.
   - Full Pollard-Brent serves as a guaranteed deterministic fallback.
6. **Per-input memoization**: Caches repeated inputs within a test case.

No third-party packages, network access, or non-deterministic randomness are used.

## Usage

### Grader mode (`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` or `/input` / `/output`)

```bash
python3 -P -s main.py
```

Reads every `*.in` file in `MAKEFUN_INPUT_DIR` (or `/input` if present) and writes matching `*.out` files to `MAKEFUN_OUTPUT_DIR` (or `/output`).

### Local stdin/stdout mode

```bash
python3 -P -s main.py <<'EOF'
3
6
28
4611686018427387903
EOF
```

Expected output:

```text
12
56
6148914702689763328
```

## License

MIT — see [LICENSE](LICENSE).
