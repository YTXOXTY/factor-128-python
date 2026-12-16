"""Factor up to 128 integers below 2^62 into primes, least CPU wins.

Method, per distinct input value (results are memoised, so repeats and
repeated sub-factors are factored once):

1. Strip the factor 2 by trailing zeros, then strip odd prime factors
   below 1000.  Instead of trial-dividing by all 168 primes, the primes
   are grouped into five chunks and one gcd against each chunk's product
   decides whether that chunk needs scanning at all; a chunk whose
   product is coprime to what is left is skipped whole.
2. The remaining cofactor has no prime factor below 1000.  A perfect
   square is split by integer square root and a perfect cube by a
   float cube root verified exactly, so prime powers never reach rho.
3. Primality is decided by deterministic Miller-Rabin: bases (2, 7, 61)
   below 2^32, and the seven bases known to decide every integer below
   2^64 above that.  Strong pseudoprimes to small base sets and
   Carmichael numbers are therefore still reported composite.
4. A composite cofactor is split with Pollard's rho in Brent's form:
   the anchor teleports at doubling block sizes, an advance phase of
   cheap steps (no product accumulation) precedes each detection phase,
   and differences against the anchor are accumulated into a product
   whose gcd with n is taken every 128 steps.  The inner loops are
   unrolled and the product is reduced modulo n every four steps,
   which measured fastest locally.  If a whole sub-block's product
   captures both factors at once (gcd == n), that sub-block is replayed
   step by step to isolate a proper factor; if a polynomial runs far
   past its expected collision time it is restarted with a different
   constant.  The polynomial constant and start are derived
   deterministically from n, so repeated runs write identical bytes
   and different inputs do not share one unlucky sequence.

Input is the single file in $MAKEFUN_INPUT_DIR (default /input);
answers go to the matching .out file in $MAKEFUN_OUTPUT_DIR
(default /output), one line per input, factors in non-decreasing
order separated by single spaces.
"""

import os
from math import gcd, isqrt


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            start = i * i
            sieve[start:limit:i] = b"\x00" * ((limit - 1 - start) // i + 1)
    return [i for i in range(limit) if sieve[i]]


# Odd primes below 1000 in five chunks: (product of chunk, chunk primes).
# Chunk prime counts are 14, 16, 23, 43, 71 (primes up to 47, 127, 251,
# 509, 997); 2 is handled separately by trailing zeros.
def _chunks():
    primes = _primes_below(1000)[1:]
    bounds = (14, 30, 53, 96, 167)
    chunks = []
    lo = 0
    for hi in bounds:
        group = primes[lo:hi]
        product = 1
        for p in group:
            product *= p
        chunks.append((product, group))
        lo = hi
    return chunks


_CHUNKS = _chunks()
_BASES_SMALL = (2, 7, 61)  # decides every n < 2^32
_BASES_LARGE = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # < 2^64
_MEMO = {}


def _is_prime(n):
    """Deterministic Miller-Rabin.  Caller guarantees n > 1 and that n
    has no prime factor below 1000, so n < 1000**2 is certainly prime."""
    if n < 1000000:
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    bases = _BASES_SMALL if n < 4294967296 else _BASES_LARGE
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


def _rho(n):
    """Return a proper divisor of composite n (no prime factor < 1000)."""
    attempt = 0
    while True:
        c = 1 + (n % 997) + attempt * 1009
        y = 2 + ((n >> 16) % 997) + attempt
        r = 1
        restart = False
        while r <= (1 << 21) and not restart:
            x = y
            # Advance phase: r cheap steps, no product accumulation.
            for _ in range(r >> 3):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r & 7):
                y = (y * y + c) % n
            # Detection phase: r steps, gcd of the difference product
            # against n every 128 steps.
            remaining = r
            q = 1
            while remaining > 0:
                ys = y
                step = 128 if remaining > 128 else remaining
                for _ in range(step >> 2):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                for _ in range(step & 3):
                    y = (y * y + c) % n
                    q *= x - y
                g = gcd(q, n)
                q = 1
                remaining -= step
                if g > 1:
                    if g < n:
                        return g
                    # Both factors landed in this sub-block: replay it
                    # one step at a time to isolate a proper factor.
                    yy = ys
                    for _ in range(step):
                        yy = (yy * yy + c) % n
                        d = gcd(x - yy, n)
                        if 1 < d < n:
                            return d
                    restart = True
                    break
            r <<= 1
        attempt += 1


def _factor_cofactor(m):
    """Prime factors (sorted tuple) of m, which has no prime factor
    below 1000.  Sorted because the memo is shared with factor(): a
    value first seen as a cofactor may later appear as an input."""
    if m == 1:
        return ()
    hit = _MEMO.get(m)
    if hit is not None:
        return hit
    root = isqrt(m)
    if root * root == m:
        result = _factor_cofactor(root) + _factor_cofactor(root)
        _MEMO[m] = result
        return result
    t = round(m ** (1.0 / 3.0))
    if t > 1 and t * t * t == m:
        part = _factor_cofactor(t)
        result = part + part + part
        _MEMO[m] = result
        return result
    if _is_prime(m):
        result = (m,)
        _MEMO[m] = result
        return result
    d = _rho(m)
    result = tuple(sorted(_factor_cofactor(d) + _factor_cofactor(m // d)))
    _MEMO[m] = result
    return result


def factor(n):
    """Sorted list of prime factors of n, with multiplicity."""
    hit = _MEMO.get(n)
    if hit is not None:
        return list(hit)
    out = []
    if n % 2 == 0:
        twos = (n & -n).bit_length() - 1
        out.extend([2] * twos)
        m = n >> twos
    else:
        m = n
    for product, group in _CHUNKS:
        if m == 1:
            break
        if gcd(m, product) > 1:
            for p in group:
                if m % p == 0:
                    while m % p == 0:
                        m //= p
                        out.append(p)
                    if m == 1:
                        break
    if m > 1:
        out.extend(_factor_cofactor(m))
    out.sort()
    _MEMO[n] = tuple(out)
    return out


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(input_dir)[0]
    with open(os.path.join(input_dir, name), "rb") as handle:
        data = handle.read().split()
    count = int(data[0])
    lines = [
        " ".join(map(str, factor(int(token))))
        for token in data[1:count + 1]
    ]
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(output_dir, out_name), "wb") as handle:
        handle.write(("\n".join(lines) + "\n").encode())


if __name__ == "__main__":
    main()
