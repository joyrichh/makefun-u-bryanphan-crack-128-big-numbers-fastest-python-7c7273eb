#!/usr/bin/env python3
"""Fastest Python factorer for up to 128 integers below 2^62.

Pipeline (everything hot runs in C big-integer code where possible):
  1. Strip small prime factors (<= 1000) with gcd against primorial
     chunks -- one C gcd per chunk instead of 168 trial divisions.
  2. Deterministic Miller-Rabin for < 2^64 (known 7-base set), pow() in C.
  3. Perfect-square check via math.isqrt.
  4. Pollard p-1 stage 1 (B = 10000), batched modulo the product of a
     group of cores: the exponentiation is a single C pow() per chunk,
     and chunking isolates a factor as soon as only one prime's p-1
     has become smooth.
  5. Batch Pollard-Brent rho modulo the product of a group of cores.
     One sequence y = (y^2 + c) mod (prod of cores) evolves componentwise
     modulo every core at once (CRT), so one Python loop iteration does
     the rho work of the whole group; a collision modulo any prime
     factor of any core makes gcd(q, product) > 1.  Brent anchor and
     phase counters are preserved across extractions (x, y reduced mod
     the remaining product), so the birthday search never restarts.

Input:  /input/<id>.in   (line 1: N, then N integers)
Output: /output/<id>.out (N lines, prime factors non-decreasing,
        single-space separated)
With no /input files, reads stdin and writes stdout (sample form).
"""
import os
import sys
from math import gcd, isqrt, prod

# ---------------------------------------------------------------- small primes
def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            start = i * i
            sieve[start::i] = b"\x00" * ((limit - start) // i + 1)
    return [i for i in range(limit + 1) if sieve[i]]


_SMALL = _primes_upto(1000)
# Primorial chunks: (product of the chunk's primes, the primes).
_CHUNKS = []
_cur, _cur_p = 1, []
for _p in _SMALL:
    if _cur * _p >= 1 << 62:
        _CHUNKS.append((_cur, _cur_p))
        _cur, _cur_p = 1, []
    _cur *= _p
    _cur_p.append(_p)
if _cur_p:
    _CHUNKS.append((_cur, _cur_p))

# Deterministic Miller-Rabin bases for n < 2^64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

_GROUP = 4        # cores per batch-rho / p-1 group (benchmark-tuned)
_BATCH = 128      # rho steps between gcd checks
_P1_BOUND = 10000
_p1_chunks = None  # lazily built exponent chunks for Pollard p-1


def _is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _classify(n, factors, cores):
    """Strip small factors; append prime factors to `factors` and any
    remaining composite core (>1000, not prime, not a square) to `cores`."""
    for chunk_prod, chunk_primes in _CHUNKS:
        if n == 1:
            return
        if gcd(n, chunk_prod) > 1:
            for p in chunk_primes:
                while n % p == 0:
                    factors.append(p)
                    n //= p
                if n == 1:
                    return
    if n == 1:
        return
    if _is_prime(n):
        factors.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        _classify(r, factors, cores)
        _classify(r, factors, cores)
        return
    cores.append(n)


def _p1_exponent_chunks():
    """Split lcm(1..B)'s prime-power factors into 8 exponent chunks of
    roughly equal bit length, so gcd checks can isolate a factor early."""
    global _p1_chunks
    if _p1_chunks is not None:
        return _p1_chunks
    prime_powers = []
    for p in _primes_upto(_P1_BOUND):
        pe = p
        while pe * p <= _P1_BOUND:
            pe *= p
        prime_powers.append(pe)
    total_bits = sum(pe.bit_length() for pe in prime_powers)
    chunks, cur, cur_bits = [], 1, 0
    for pe in prime_powers:
        cur *= pe
        cur_bits += pe.bit_length()
        if cur_bits >= total_bits // 8 and len(chunks) < 7:
            chunks.append(cur)
            cur, cur_bits = 1, 0
    chunks.append(cur)
    _p1_chunks = chunks
    return chunks


def _brent_split_group(cores, splits, unsplit):
    """Batch Pollard-Brent over `cores` (list).  Proper factors go into
    splits[core]; cores that resist go to `unsplit` for individual rho."""
    remaining = list(cores)
    modulus = prod(remaining)
    c = 1
    y = 2 % modulus
    r = 1
    while remaining:
        x = y
        for _ in range(r):
            y = (y * y + c) % modulus
        k = 0
        q = 1
        restart = False
        while k < r:
            ys = y
            steps = _BATCH if _BATCH < r - k else r - k
            for _ in range(steps):
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            k += steps
            d = gcd(q, modulus)
            if d == 1:
                continue
            still = []
            for v in remaining:
                g = gcd(d, v)
                if 1 < g < v:
                    splits[v] = g
                elif g == v:
                    # Both factors collided inside this batch (or q == 0
                    # mod v): replay the batch modulo v alone to isolate
                    # a proper factor.
                    xi, yi, found = x % v, ys % v, None
                    for _ in range(steps):
                        yi = (yi * yi + c) % v
                        gg = gcd(xi - yi, v)
                        if 1 < gg < v:
                            found = gg
                            break
                    if found is not None:
                        splits[v] = found
                    else:
                        # Do not let this core poison the batch anchor;
                        # hand it to individual rho with a fresh polynomial.
                        unsplit.append(v)
                else:
                    still.append(v)
            if len(still) == len(remaining):
                # No core split and none handed off: dead polynomial.
                c += 1
                y = (y + 1) % modulus
                r = 1
                restart = True
                break
            remaining = still
            if not remaining:
                return
            modulus = prod(remaining)
            x %= modulus
            y %= modulus
            q = 1
            # Same Brent phase (r, k) continues modulo the smaller product:
            # componentwise dynamics for the remaining cores are unchanged.
        if restart:
            continue
        r *= 2
        if r > 1 << 21:
            unsplit.extend(remaining)
            return


def _split_cores(cores):
    """Return {core: proper factor} for every core in `cores`."""
    splits = {}
    unsplit = []
    use_p1 = len(cores) >= 8
    chunks = _p1_exponent_chunks() if use_p1 else None
    for i in range(0, len(cores), _GROUP):
        group = cores[i : i + _GROUP]
        if use_p1:
            modulus = prod(group)
            a = 2
            remaining = list(group)
            for chunk in chunks:
                if not remaining:
                    break
                a = pow(a, chunk, modulus)
                d = gcd(a - 1, modulus)
                if d == 1:
                    continue
                still = []
                for v in remaining:
                    g = gcd(d, v)
                    if 1 < g < v:
                        splits[v] = g
                    else:
                        still.append(v)
                remaining = still
            group = remaining
        if group:
            _brent_split_group(group, splits, unsplit)
    # Individual fallback (fresh polynomial per core) for resisters.
    for v in unsplit:
        if v in splits:
            continue
        got = {}
        rest = []
        _brent_split_group([v], got, rest)
        if v in got:
            splits[v] = got[v]
        else:
            # Last resort: deterministic trial division.  A core is < 2^62
            # with all factors > 1000, so this terminates; it exists only
            # so the program can never hang or crash on a pathological core.
            p = 1009
            while p * p <= v and v % p:
                p += 2
            splits[v] = p if v % p == 0 else v
    return splits


_cache = {}


def _factor(n):
    """Sorted prime factor list of n (n >= 2)."""
    hit = _cache.get(n)
    if hit is not None:
        return list(hit)
    factors, cores = [], []
    _classify(n, factors, cores)
    if cores:
        # Resolve cores; batch-split all of them together when called via
        # factor_all (cores are pre-collected there).  Here (single n)
        # split whatever cores this number produced.
        splits = _split_cores(list(dict.fromkeys(cores)))
        for core in cores:
            d = splits[core]
            if d == core:
                factors.append(core)
            else:
                factors.extend(_factor(d))
                factors.extend(_factor(core // d))
    factors.sort()
    _cache[n] = tuple(factors)
    return factors


def factor_all(xs):
    """Factor every x, batching the hard cores of all numbers together."""
    per_number = []
    all_cores = []
    for x in xs:
        hit = _cache.get(x)
        if hit is not None:
            per_number.append((list(hit), []))
            continue
        factors, cores = [], []
        _classify(x, factors, cores)
        per_number.append((factors, cores))
        all_cores.extend(cores)
    if all_cores:
        unique = list(dict.fromkeys(all_cores))
        splits = _split_cores(unique)
        core_factors = {}
        for core in unique:
            d = splits[core]
            if d == core:
                core_factors[core] = [core]
            else:
                core_factors[core] = _factor(d) + _factor(core // d)
        for x, (factors, cores) in zip(xs, per_number):
            for core in cores:
                factors.extend(core_factors[core])
            factors.sort()
            _cache[x] = tuple(factors)
    else:
        for x, (factors, _cores) in zip(xs, per_number):
            factors.sort()
            _cache[x] = tuple(factors)
    return [factors for factors, _cores in per_number]


def solve_bytes(data):
    ints = list(map(int, data.split()))
    if not ints:
        return ""
    n, xs = ints[0], ints[1:]
    if len(xs) > n:
        xs = xs[:n]
    if not xs:
        return ""
    lines = [" ".join(map(str, factors)) for factors in factor_all(xs)]
    return "\n".join(lines) + "\n"


def main(argv):
    if len(argv) > 1:
        out = []
        for path in argv[1:]:
            with open(path, "rb") as fh:
                out.append(solve_bytes(fh.read()))
        sys.stdout.write("".join(out))
        return
    in_dir = "/input"
    if os.path.isdir(in_dir):
        names = sorted(
            name
            for name in os.listdir(in_dir)
            if os.path.isfile(os.path.join(in_dir, name))
        )
        in_files = [name for name in names if name.endswith(".in")] or names
        if in_files:
            os.makedirs("/output", exist_ok=True)
            for name in in_files:
                with open(os.path.join(in_dir, name), "rb") as fh:
                    result = solve_bytes(fh.read())
                stem = name[:-3] if name.endswith(".in") else name
                with open(os.path.join("/output", stem + ".out"), "w") as fh:
                    fh.write(result)
            return
    if sys.stdin.isatty():
        return
    sys.stdout.write(solve_bytes(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main(sys.argv)
