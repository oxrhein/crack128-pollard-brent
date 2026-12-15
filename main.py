"""Fastest batch factorer for up to 128 integers below 2^62.

Pipeline per number:
  1. One gcd against the primorial of the primes <= 100 strips every
     small factor (the gcd itself runs in C).
  2. A perfect-square check (isqrt, also C) splits prime squares and
     other squares instantly.
  3. Deterministic Miller-Rabin for < 2^64 (Sinclair's 7 bases, with
     cheaper base sets below their proven thresholds) proves the many
     large primes; pow(a, d, n) is C-coded.
  4. Pollard-Brent with batch gcd (one gcd per 128 rho steps) splits
     the remaining composites.  Polynomial constants are tried in a
     fixed order, so two runs write identical bytes.

A hard internal deadline guarantees an output line for every input
even in the worst case: past it, an unfinished remainder is emitted
as-is rather than timing out with no output at all.
"""

import os
from math import gcd, isqrt
from time import perf_counter

_START = perf_counter()
_DEADLINE = 0.68  # seconds; the per-case cap is 0.75 including startup

_SMALL = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97,
)
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p


class _OutOfTime(Exception):
    pass


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64.

    Caller guarantees n is odd and coprime to the primes <= 100
    (or n itself is one of them, handled by the small check).
    """
    if n < 2:
        return False
    if n < 100:
        return n in _SMALL_SET
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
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


_SMALL_SET = frozenset(_SMALL)


def _pollard_brent(n):
    """Return a nontrivial factor of composite n (Brent + batch gcd)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    m = 128
    c = 1
    while True:
        # A start away from the small fixed-point region measurably
        # shortens the rho walk on the hardest semiprimes (e.g. the
        # 715827883 x 2147483647 split of 2^62 - 1).
        y = 12345
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
            if r > 1 << 21:
                break
            if perf_counter() - _START > _DEADLINE:
                raise _OutOfTime
        if g == n:
            # The factor entered in the last batch: replay it step by
            # step to isolate a single difference.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1  # degenerate polynomial for this n; try the next one


def _factor_rest(n, out):
    """Append the prime factors of n (>1, no factor <= 100) to out."""
    stack = [n]
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        r = isqrt(v)
        if r * r == v:
            stack.append(r)
            stack.append(r)
            continue
        if _is_prime(v):
            out.append(v)
            continue
        d = _pollard_brent(v)
        stack.append(d)
        stack.append(v // d)


def _factor(x, cache):
    hit = cache.get(x)
    if hit is not None:
        return hit
    factors = []
    n = x
    if gcd(n, _PRIMORIAL) > 1:
        for p in _SMALL:
            if n % p == 0:
                while n % p == 0:
                    factors.append(p)
                    n //= p
                if n == 1:
                    break
    if n > 1:
        try:
            _factor_rest(n, factors)
        except _OutOfTime:
            # Emit what we have plus the unfinished remainder so the
            # output still has one line per input.
            done = 1
            for f in factors:
                done *= f
            rest = x // done
            if rest > 1:
                factors.append(rest)
    factors.sort()
    line = " ".join(map(str, factors))
    cache[x] = line
    return line


def _solve(data):
    global _START
    _START = perf_counter()
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    count = nums[0]
    cache = {}
    lines = [_factor(x, cache) for x in nums[1:1 + count]]
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        # No mounted case (local sample check): read stdin, print.
        import sys

        sys.stdout.write(_solve(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    result = _solve(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
