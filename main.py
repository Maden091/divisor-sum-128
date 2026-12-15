"""Fast deterministic divisor-sum (sigma) solver for 62-bit integers.

Reads N and N integers X (2 <= X < 2^62) from MAKEFUN_INPUT_DIR/*.in,
/input/*.in, or stdin, and writes sigma(X) for each integer to the
corresponding output file or stdout.
"""

from math import gcd, isqrt, log, log2, prod
import os
import re
import sys

# Deterministic Miller-Rabin base sets
_MR_BASES_32 = (2, 7, 61)
_MR_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _sieve_primes(limit: int) -> list[int]:
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0] = 0
    flags[1] = 0
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            flags[p * p :: p] = bytearray(len(flags[p * p :: p]))
    return [i for i, v in enumerate(flags) if v]


# Small primes for fast trial-stripping via chunked primorial GCD
_TRIAL_LIMIT = 1009
_TRIAL_PRIMES = _sieve_primes(_TRIAL_LIMIT)
_ODD_TRIAL_PRIMES = _TRIAL_PRIMES[1:]
_ODD_TRIAL_SET = frozenset(_ODD_TRIAL_PRIMES)
_TRIAL_SQ_BOUND = _TRIAL_LIMIT * _TRIAL_LIMIT

_TRIAL_CHUNKS: list[tuple[int, list[int]]] = []
for _idx in range(0, len(_ODD_TRIAL_PRIMES), 24):
    _grp = _ODD_TRIAL_PRIMES[_idx : _idx + 24]
    _TRIAL_CHUNKS.append((prod(_grp), _grp))
_TRIAL_PRIMORIAL = prod(chunk[0] for chunk in _TRIAL_CHUNKS)


# SIQS configuration and lazily initialized tables (for hard 46..62-bit composites)
_SIQS_FB_LIMIT = 480
_SIQS_HALF_M = 2048
_SIQS_SIEVE_LEN = 2 * _SIQS_HALF_M
_SIQS_BIG_CUTOFF = 150
_SIQS_LP_MAX = 60000
_SIQS_SLACK = 4

_SIQS_STATE = None
_SIQS_THRESH_CACHE: dict[int, re.Pattern[bytes]] = {}


def _get_thresh_re(threshold: int) -> re.Pattern[bytes]:
    pat = _SIQS_THRESH_CACHE.get(threshold)
    if pat is None:
        pat = re.compile(bytes(f"[\\x{threshold:02x}-\\xff]", "ascii"))
        _SIQS_THRESH_CACHE[threshold] = pat
    return pat


def _get_siqs_tables():
    global _SIQS_STATE
    if _SIQS_STATE is not None:
        return _SIQS_STATE

    siqs_primes = [p for p in _TRIAL_PRIMES if p <= _SIQS_FB_LIMIT]
    log2p = {p: int(round(log2(p) * 2)) for p in siqs_primes}

    sqrt_mod = {}
    for p in siqs_primes[1:]:
        tbl = [-1] * p
        tbl[0] = 0
        for x in range(1, (p >> 1) + 1):
            tbl[(x * x) % p] = x
        sqrt_mod[p] = tbl

    pat_int = {}
    for p in siqs_primes:
        if p > _SIQS_BIG_CUTOFF:
            break
        lp = log2p[p]
        unit = bytes([lp]) + b"\x00" * (p - 1)
        pat = (unit * (_SIQS_SIEVE_LEN // p + 1))[:_SIQS_SIEVE_LEN]
        pat_int[p] = int.from_bytes(pat, "little")

    pat2 = pat_int[2]
    pat2_mod8 = {
        1: pat2 * 3,  # divisible by 8 -> +6
        5: pat2 * 2,  # divisible by 4 -> +4
        3: pat2,      # divisible by 2 -> +2
        7: pat2,      # divisible by 2 -> +2
    }
    mult_ks = tuple(
        (k, -0.5 * log(k))
        for k in (1, 3, 5, 7, 11, 13, 15, 17, 19, 21, 23, 29, 31, 33, 35, 37)
    )
    mult_info = tuple(
        (p, log(p) / p, sqrt_mod[p]) for p in siqs_primes[1:11]
    )
    odd_meta = tuple(
        (p, log2p[p], sqrt_mod[p], pat_int.get(p))
        for p in siqs_primes[1:]
    )
    _SIQS_STATE = (pat2_mod8, mult_ks, mult_info, odd_meta)
    return _SIQS_STATE


def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin primality test for all 0 <= n < 2^64."""
    if n < 2:
        return False
    if n < 4:
        return True
    if (n & 1) == 0:
        return False
    if n < _TRIAL_SQ_BOUND:
        return gcd(n, _TRIAL_PRIMORIAL) == 1 or n in _ODD_TRIAL_SET

    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    bases = _MR_BASES_32 if n < 4759123141 else _MR_BASES_64

    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_brent(n: int, max_r: int = 0) -> int:
    """Deterministic Pollard-Rho with Brent cycle detection and batched GCD.

    When max_r > 0, stops early if no factor is found within r <= max_r.
    """
    if (n & 1) == 0:
        return 2
    c_limit = 2 if max_r > 0 else 256
    for c in range(1, c_limit):
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            if max_r > 0 and r > max_r:
                break
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                g = gcd(q, n)
                k += lim
            r <<= 1
        if g == 1:
            continue
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if 1 < g < n:
            return g
    return 0


def _siqs_factor(n: int) -> int:
    """Self-Initializing Quadratic Sieve accelerated with bigint byte-sieving."""
    pat2_mod8, mult_ks, mult_info, odd_meta = _get_siqs_tables()
    best_k = 1
    best_score = -1e9
    for k, base_sc in mult_ks:
        kn = k * n
        sc = base_sc
        kn8 = kn & 7
        if kn8 == 1:
            sc += 1.3863
        elif kn8 == 5:
            sc += 0.6931
        else:
            sc += 0.3466
        for p, w, tbl in mult_info:
            t = tbl[kn % p]
            if t > 0:
                sc += 2.0 * w
            elif t == 0:
                sc += w
        if sc > best_score:
            best_score = sc
            best_k = k

    kn = best_k * n
    s = isqrt(kn)
    if s * s == kn:
        g = gcd(s, n)
        if 1 < g < n:
            return g

    fb = [-1, 2]
    fb_roots = [0, 0]
    fb_log = [0, 2]
    fb_pat = [None, None]
    for p, lp, tbl, pat in odd_meta:
        t = tbl[kn % p]
        if t > 0:
            fb.append(p)
            fb_roots.append(t)
            fb_log.append(lp)
            fb_pat.append(pat)
        elif t == 0:
            g = gcd(p, n)
            if 1 < g < n:
                return g

    num_fb = len(fb)
    if num_fb < 10:
        return 0

    chunks = []
    step = max(1, (num_fb - 2 + 3) >> 2)
    for st in range(2, num_fb, step):
        en = min(num_fb, st + step)
        chunks.append((prod(fb[st:en]), st, en))
    fb_prod = prod(c[0] for c in chunks)
    lp_bound = min(fb[-1] * fb[-1], _SIQS_LP_MAX)
    lp_log2 = int(round(log2(lp_bound) * 2))

    basis: dict[int, tuple[int, int]] = {}
    rel_list: list[tuple[int, list[tuple[int, int]], int]] = []
    partials: dict[int, tuple[int, int, list[tuple[int, int]], int]] = {}

    def factor_smooth(v_signed: int) -> tuple[int, list[tuple[int, int]]]:
        mask = 0
        pairs: list[tuple[int, int]] = []
        v = v_signed
        if v < 0:
            v = -v
            mask = 1
            pairs.append((0, 1))
        tz = (v & -v).bit_length() - 1
        if tz:
            v >>= tz
            pairs.append((1, tz))
            if tz & 1:
                mask |= 2
        if v > 1:
            for cprod, st, en in chunks:
                g = gcd(v, cprod)
                if g == 1:
                    continue
                for j in range(st, en):
                    p = fb[j]
                    if g % p == 0:
                        cnt = 0
                        while v % p == 0:
                            v //= p
                            cnt += 1
                        pairs.append((j, cnt))
                        if cnt & 1:
                            mask |= 1 << j
                        if v == 1:
                            return mask, pairs
        return mask, pairs

    def try_add(
        x_mod: int,
        pairs: list[tuple[int, int]],
        mask: int,
        extra_p: int = 1,
    ) -> int:
        idx = len(rel_list)
        rel_list.append((x_mod, pairs, extra_p))
        m = mask
        comb = 1 << idx
        while m:
            bit = m.bit_length() - 1
            if bit in basis:
                bm, bc = basis[bit]
                m ^= bm
                comb ^= bc
            else:
                basis[bit] = (m, comb)
                return 0

        x_prod = 1
        y_prod = 1
        exps = [0] * num_fb
        c = comb
        while c:
            lsb = c & -c
            ri = lsb.bit_length() - 1
            c ^= lsb
            rx, rpairs, ep = rel_list[ri]
            x_prod = (x_prod * rx) % n
            if ep > 1:
                y_prod = (y_prod * ep) % n
            for j, e in rpairs:
                exps[j] += e
        for j in range(1, num_fb):
            e = exps[j] >> 1
            if e:
                y_prod = (y_prod * pow(fb[j], e, n)) % n

        g = gcd(x_prod - y_prod, n)
        if 1 < g < n:
            return g
        g = gcd(x_prod + y_prod, n)
        if 1 < g < n:
            return g
        return 0

    half_m = _SIQS_HALF_M
    sieve_len = _SIQS_SIEVE_LEN
    target_a = max(1000, isqrt(2 * kn) // half_m)
    p_target = max(19, int(round(target_a ** (1.0 / 3.0))))

    mid = 2
    while mid < num_fb and fb[mid] < p_target:
        mid += 1
    lo_i = max(2, mid - 5)
    hi_i = min(num_fb, mid + 6)
    pool = list(range(lo_i, hi_i))
    if len(pool) < 3:
        pool = list(range(max(2, num_fb - 7), num_fb))

    scored = []
    np = len(pool)
    for ii in range(np):
        p1 = fb[pool[ii]]
        for jj in range(ii + 1, np):
            p12 = p1 * fb[pool[jj]]
            for kk in range(jj + 1, np):
                a_val = p12 * fb[pool[kk]]
                ratio = a_val / target_a if a_val >= target_a else target_a / a_val
                scored.append((ratio, pool[ii], pool[jj], pool[kk], a_val))
    scored.sort(key=lambda item: item[0])

    pat2 = pat2_mod8[kn & 7]
    byte_buf_len = sieve_len + _SIQS_BIG_CUTOFF + 4

    for _, i1, i2, i3, a in scored[:20]:
        a_mask = (1 << i1) | (1 << i2) | (1 << i3)
        a_pairs = [(i1, 1), (i2, 1), (i3, 1)]
        q1, q2, q3 = fb[i1], fb[i2], fb[i3]
        a1 = q2 * q3
        a2 = q1 * q3
        a3 = q1 * q2
        b1 = a1 * ((fb_roots[i1] * pow(a1, -1, q1)) % q1)
        b2_c = a2 * ((fb_roots[i2] * pow(a2, -1, q2)) % q2)
        b3_c = a3 * ((fb_roots[i3] * pow(a3, -1, q3)) % q3)
        b = b1 + b2_c + b3_c
        b2_2 = 2 * b2_c
        b3_2 = 2 * b3_c

        max_r = max(a * half_m * half_m, kn // a)
        th = int(round(log2(max(2, max_r)) * 2)) - lp_log2 - _SIQS_SLACK
        if th < 6:
            th = 6
        elif th > 120:
            th = 120
        finditer = _get_thresh_re(th).finditer

        big_items = []
        small_items = []
        for j in range(2, num_fb):
            if j == i1 or j == i2 or j == i3:
                continue
            p = fb[j]
            ai = pow(a, -1, p)
            t = fb_roots[j]
            r1 = (ai * (t - b) + half_m) % p
            r2 = (ai * (-t - b) + half_m) % p
            d2 = (ai * b2_2) % p
            d3 = (ai * b3_2) % p
            pat = fb_pat[j]
            if pat is not None:
                big_items.append([p, pat, r1, r2, d2, d3])
            else:
                small_items.append([p, fb_log[j], r1, r2, d2, d3])

        for step_idx in range(4):
            c_val = (b * b - kn) // a
            r2_off = (1 - b + half_m) & 1
            sieve_int = pat2 << (r2_off << 3)
            for item in big_items:
                pat = item[1]
                r1 = item[2]
                r2 = item[3]
                sieve_int += pat << (r1 << 3)
                if r2 != r1:
                    sieve_int += pat << (r2 << 3)
            sieve = bytearray(sieve_int.to_bytes(byte_buf_len, "little")[:sieve_len])
            for item in small_items:
                p = item[0]
                lp = item[1]
                r1 = item[2]
                r2 = item[3]
                for idx_s in range(r1, sieve_len, p):
                    sieve[idx_s] += lp
                if r2 != r1:
                    for idx_s in range(r2, sieve_len, p):
                        sieve[idx_s] += lp

            two_b = 2 * b
            for m_obj in finditer(sieve):
                x = m_obj.start() - half_m
                r_val = (a * x + two_b) * x + c_val
                if r_val == 0:
                    continue
                v = -r_val if r_val < 0 else r_val
                tz = (v & -v).bit_length() - 1
                if tz:
                    v >>= tz
                g = gcd(v, fb_prod)
                while g > 1:
                    v //= g
                    if v == 1:
                        break
                    g = gcd(v, g)
                if v == 1:
                    mask, pairs = factor_smooth(r_val)
                    res = try_add((a * x + b) % n, pairs + a_pairs, mask ^ a_mask)
                    if res:
                        return res
                elif v < lp_bound:
                    axb = (a * x + b) % n
                    if v in partials:
                        px, pr, pa_pairs, pa_mask = partials[v]
                        m1, p1 = factor_smooth(r_val // v)
                        m2, p2 = factor_smooth(pr)
                        res = try_add(
                            (axb * px) % n,
                            p1 + p2 + a_pairs + pa_pairs,
                            m1 ^ m2 ^ a_mask ^ pa_mask,
                            v,
                        )
                        if res:
                            return res
                    else:
                        partials[v] = (axb, r_val // v, a_pairs, a_mask)

            if step_idx == 0:
                b -= b2_2
                for item in big_items:
                    p = item[0]
                    d = item[4]
                    r1 = item[2] + d
                    item[2] = r1 - p if r1 >= p else r1
                    r2 = item[3] + d
                    item[3] = r2 - p if r2 >= p else r2
                for item in small_items:
                    p = item[0]
                    d = item[4]
                    r1 = item[2] + d
                    item[2] = r1 - p if r1 >= p else r1
                    r2 = item[3] + d
                    item[3] = r2 - p if r2 >= p else r2
            elif step_idx == 1:
                b -= b3_2
                for item in big_items:
                    p = item[0]
                    d = item[5]
                    r1 = item[2] + d
                    item[2] = r1 - p if r1 >= p else r1
                    r2 = item[3] + d
                    item[3] = r2 - p if r2 >= p else r2
                for item in small_items:
                    p = item[0]
                    d = item[5]
                    r1 = item[2] + d
                    item[2] = r1 - p if r1 >= p else r1
                    r2 = item[3] + d
                    item[3] = r2 - p if r2 >= p else r2
            elif step_idx == 2:
                b += b2_2
                for item in big_items:
                    p = item[0]
                    d = item[4]
                    r1 = item[2] - d
                    item[2] = r1 + p if r1 < 0 else r1
                    r2 = item[3] - d
                    item[3] = r2 + p if r2 < 0 else r2
                for item in small_items:
                    p = item[0]
                    d = item[4]
                    r1 = item[2] - d
                    item[2] = r1 + p if r1 < 0 else r1
                    r2 = item[3] - d
                    item[3] = r2 + p if r2 < 0 else r2
    return 0


def _exact_cbrt(n: int) -> int:
    """Return exact integer cube root of n if n is a perfect cube, else 0."""
    c = int(round(n ** (1.0 / 3.0)))
    # Adjust for any floating-point rounding near 2^62
    while (c + 1) * (c + 1) * (c + 1) <= n:
        c += 1
    while c * c * c > n:
        c -= 1
    return c if c * c * c == n else 0


def _split_composite(n: int) -> int:
    """Find a nontrivial factor of an odd composite n with no factors <= 1009."""
    r = isqrt(n)
    if r * r == n:
        return r
    c = _exact_cbrt(n)
    if c > 1:
        return c
    if n.bit_length() >= 46:
        # Quick Brent pass strips medium factors up to ~2^16 before invoking SIQS
        f = _pollard_brent(n, max_r=128)
        if f:
            return f
        f = _siqs_factor(n)
        if f:
            return f
    return _pollard_brent(n)


def _factor_large(n: int, counts: dict[int, int]) -> None:
    """Factor an odd integer n (with no prime factors <= 1009) into counts."""
    stack = [n]
    while stack:
        cur = stack.pop()
        if cur == 1:
            continue
        if cur < _TRIAL_SQ_BOUND or is_prime(cur):
            counts[cur] = counts.get(cur, 0) + 1
            continue
        f = _split_composite(cur)
        stack.append(f)
        stack.append(cur // f)


def divisor_sum(x: int) -> int:
    """Compute sigma(x), the sum of all positive divisors of x."""
    if x <= 1:
        return 1 if x == 1 else 0

    n = x
    total = 1

    # Strip factors of 2 in O(1)
    tz = (n & -n).bit_length() - 1
    if tz:
        n >>= tz
        total = (1 << (tz + 1)) - 1

    # Strip odd primes <= 1009 via primorial GCD
    if n > 1 and gcd(n, _TRIAL_PRIMORIAL) > 1:
        for chunk_prod, primes in _TRIAL_CHUNKS:
            g = gcd(n, chunk_prod)
            if g == 1:
                continue
            for p in primes:
                if g % p == 0:
                    term = 1
                    p_sum = 1
                    while n % p == 0:
                        n //= p
                        term *= p
                        p_sum += term
                    total *= p_sum
                    if n == 1:
                        return total

    if n == 1:
        return total

    # Any remaining n < 1009^2 is guaranteed prime
    if n < _TRIAL_SQ_BOUND or is_prime(n):
        return total * (n + 1)

    # Check perfect square fast path for remaining large composite
    r = isqrt(n)
    if r * r == n:
        if r < _TRIAL_SQ_BOUND or is_prime(r):
            return total * (1 + r * (1 + r))
        counts: dict[int, int] = {}
        _factor_large(r, counts)
        for p, e in counts.items():
            e2 = e << 1
            total *= (pow(p, e2 + 1) - 1) // (p - 1)
        return total

    counts = {}
    _factor_large(n, counts)
    for p, e in counts.items():
        if e == 1:
            total *= p + 1
        elif e == 2:
            total *= 1 + p * (1 + p)
        else:
            total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def solve_text(raw: str) -> str:
    tokens = raw.split()
    if not tokens:
        return ""
    count = int(tokens[0])
    if count <= 0:
        return ""
    available = min(count, len(tokens) - 1)
    cache: dict[int, int] = {}
    out_lines: list[str] = []
    for tok in tokens[1 : 1 + available]:
        x = int(tok)
        ans = cache.get(x)
        if ans is None:
            ans = divisor_sum(x)
            cache[x] = ans
        out_lines.append(str(ans))
    return "\n".join(out_lines) + "\n"


def _process_directory(in_dir: str, out_dir: str) -> bool:
    in_files = sorted(
        e.name
        for e in os.scandir(in_dir)
        if e.is_file() and e.name.endswith(".in")
    )
    if not in_files:
        return False
    if not os.path.isdir(out_dir):
        os.makedirs(out_dir, exist_ok=True)
    for name in in_files:
        in_path = os.path.join(in_dir, name)
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        with open(in_path, "r", encoding="utf-8") as fin:
            result = solve_text(fin.read())
        with open(out_path, "w", encoding="utf-8") as fout:
            fout.write(result)
    return True


def main() -> None:
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR")

    if in_dir and os.path.isdir(in_dir):
        if _process_directory(in_dir, out_dir or "/output"):
            return
    elif os.path.isdir("/input"):
        if _process_directory("/input", out_dir or "/output"):
            return

    raw = sys.stdin.read()
    result = solve_text(raw)
    if result:
        sys.stdout.write(result)


if __name__ == "__main__":
    main()
