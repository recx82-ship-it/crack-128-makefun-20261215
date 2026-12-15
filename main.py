"""Factor up to 128 integers below 2^62 into primes, fast.

Strategy, cheapest test first:
  1. One gcd against the primorial of the primes below 1000 strips every
     small factor at once (a single C-level gcd instead of 168 Python
     modulo operations).
  2. A remainder below 1009^2 with no factor under 1000 must be prime.
  3. A perfect-square check catches prime squares before any rho work.
  4. Deterministic Miller-Rabin for n < 2^64 (the seven bases
     2, 325, 9375, 28178, 450775, 9780504, 1795265022 decide every
     n below 2^64), with fewer bases for smaller n where published
     bounds allow it.
  5. A few Fermat steps catch products of two close primes.
  6. Pollard's rho with Brent's cycle search and batched gcd splits
     whatever is left.  When several numbers need rho at once, one
     rho sequence runs modulo their product (in groups whose product
     stays under ~384 bits), so a single big-integer step advances
     every number in the group and one gcd harvests whichever
     collisions have happened; both halves are factored recursively.

Reads /input/<id>.in (or $MAKEFUN_INPUT_DIR) and writes
/output/<id>.out (or $MAKEFUN_OUTPUT_DIR).  With no input file it
falls back to stdin -> stdout, as in the brief's sample check.
"""

import os
import sys
from math import gcd, isqrt


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i:limit:i] = b"\x00" * len(sieve[i * i:limit:i])
    return [i for i in range(limit) if sieve[i]]


_SMALL = _primes_below(1000)
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p

# Deterministic Miller-Rabin base sets by size (published bounds):
#   n < 2,152,302,898,747          -> bases 2, 3, 5, 7, 11
#   n < 341,550,071,728,321        -> bases 2, 3, 5, 7, 11, 13, 17
#   n < 2^64                       -> Sinclair's seven bases
_BASES_SMALL = (2, 3, 5, 7, 11)
_BASES_MID = (2, 3, 5, 7, 11, 13, 17)
_BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic primality for n < 2^64; n has no factor < 1000."""
    if n < 2152302898747:
        bases = _BASES_SMALL
    elif n < 341550071728321:
        bases = _BASES_MID
    else:
        bases = _BASES_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _rho(n):
    """Return a nontrivial factor of composite n (Brent's rho)."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = m if r - k > m else r - k
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # unlucky polynomial; retry with the next constant


def _rho_batch(ns):
    """One nontrivial factor for each composite in ns, as a list.

    Runs a single Brent rho sequence modulo the product of ns; a
    collision modulo any prime factor of any member shows up in the
    batched gcd, and each member then claims its share of that gcd.
    A member whose whole value divides the gcd (both its factors
    collided in the same batch) falls back to a private rho run.
    """
    if len(ns) == 1:
        return [_rho(ns[0])]
    pending = list(range(len(ns)))
    found = [0] * len(ns)
    modulus = 1
    for n in ns:
        modulus *= n
    y = 2
    r = 1
    q = 1
    while pending:
        x = y
        for _ in range(r):
            y = (y * y + 1) % modulus
        k = 0
        while k < r and pending:
            step = 128 if r - k > 128 else r - k
            for _ in range(step):
                y = (y * y + 1) % modulus
                q = q * (x - y) % modulus
            g = gcd(q, modulus)
            k += 128
            if g > 1:
                still = []
                for i in pending:
                    d = gcd(g, ns[i])
                    if d == 1:
                        still.append(i)
                    elif d == ns[i]:
                        found[i] = _rho(ns[i])
                    else:
                        found[i] = d
                pending = still
                if pending:
                    modulus = 1
                    for i in pending:
                        modulus *= ns[i]
                    x %= modulus
                    y %= modulus
                    q = 1
        r <<= 1
        if r > 1 << 21:
            # Far past any plausible collision time for factors
            # below 2^31; finish the stragglers privately.
            for i in pending:
                found[i] = _rho(ns[i])
            break
    return found


def _split_all(ns):
    """A nontrivial factor for each n in ns, batching rho by size."""
    order = sorted(range(len(ns)), key=lambda i: -ns[i].bit_length())
    found = [0] * len(ns)
    group = []
    bits = 0
    for i in order:
        size = ns[i].bit_length()
        if group and bits + size > 384:
            for j, d in zip(group, _rho_batch([ns[j] for j in group])):
                found[j] = d
            group = []
            bits = 0
        group.append(i)
        bits += size
    if group:
        for j, d in zip(group, _rho_batch([ns[j] for j in group])):
            found[j] = d
    return found


def _classify(owner, n, out, pending):
    """Sort n (no prime factor < 1000) into prime factors in out,
    or append (owner, n) to pending if rho must split it."""
    if n == 1:
        return
    if n < 1018081:  # 1009^2: no room for two factors >= 1009
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        _classify(owner, r, out, pending)
        _classify(owner, r, out, pending)
        return
    if _is_prime(n):
        out.append(n)
        return
    # A few Fermat steps: instant when the two factors are close.
    a = r + 1
    b2 = a * a - n
    for _ in range(64):
        b = isqrt(b2)
        if b * b == b2:
            _classify(owner, a - b, out, pending)
            _classify(owner, a + b, out, pending)
            return
        b2 += 2 * a + 1
        a += 1
    pending.append((owner, n))


def _strip_small(n, out):
    """Move prime factors below 1000 from n into out; return the rest."""
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in _SMALL:
            if g == 1:
                break
            if g % p == 0:
                g //= p
                while n % p == 0:
                    out.append(p)
                    n //= p
            elif p * p > g:
                # No prime up to sqrt(g) divides g: g itself is prime.
                while n % g == 0:
                    out.append(g)
                    n //= g
                g = 1
                break
    return n


def factor_all(values):
    """Map each distinct value to its sorted prime factors."""
    results = {}
    pending = []
    for x in values:
        if x in results:
            continue
        out = []
        results[x] = out
        rest = _strip_small(x, out)
        if rest > 1:
            _classify(x, rest, out, pending)
    while pending:
        unique = list({n for _, n in pending})
        splits = dict(zip(unique, _split_all(unique)))
        following = []
        for owner, n in pending:
            d = splits[n]
            _classify(owner, d, results[owner], following)
            _classify(owner, n // d, results[owner], following)
        pending = following
    for out in results.values():
        out.sort()
    return results


def factor(n):
    """Sorted list of prime factors of n >= 2, with multiplicity."""
    return factor_all([n])[n]


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    values = nums[1:1 + nums[0]]
    results = factor_all(values)
    return "\n".join(" ".join(map(str, results[x])) for x in values) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        sys.stdout.write(solve(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    result = solve(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
