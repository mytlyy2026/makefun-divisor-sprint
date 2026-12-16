# Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.
# Pipeline: strip prime factors up to 1000 with one primorial gcd per
# number, strip factors up to 100000 with a single batch gcd over all
# leftovers, then factor what remains (coprime to every stripped
# prime) with exact square/cube shortcuts, tiered deterministic
# Miller-Rabin for < 2^64, a short Fermat attempt and a Pollard p-1
# stage for large composites, and single-pass Brent Pollard rho with
# batched gcd. Sigma is the product of the geometric series of each
# prime power, computed in exact integers.
import os
from math import gcd, isqrt


def _primes_upto(limit):
    # Odd-only sieve: index i holds the odd number 2*i + 1.
    bs = bytearray(b"\x01") * ((limit + 1) // 2)
    for i in range(3, isqrt(limit) + 1, 2):
        if bs[i // 2]:
            bs[i * i // 2 :: i] = b"\x00" * len(bs[i * i // 2 :: i])
    return [2] + [2 * i + 1 for i in range(1, len(bs)) if bs[i]]


def _tree_product(values):
    level = list(values)
    while len(level) > 1:
        nxt = [level[i] * level[i + 1] for i in range(0, len(level) - 1, 2)]
        if len(level) % 2:
            nxt.append(level[-1])
        level = nxt
    return level[0] if level else 1


PRIMES = _primes_upto(100000)
PRIME_SET = frozenset(PRIMES)
PRIMES_1K = tuple(p for p in PRIMES if p <= 1000)

# Primorial over primes <= 1000, chunk products (< 2^2048 each) over
# the primes in (1000, 100000] for naming batch-gcd hits, and the full
# primorial to 100000 assembled from the chunks by a product tree
# (sequential multiplication into a 144k-bit accumulator is quadratic).
PRIM_1K = _tree_product(PRIMES_1K)
CHUNKS = []
_prod = 1
_cur = []
for _p in PRIMES:
    if _p <= 1000:
        continue
    if _prod.bit_length() > 2000:
        CHUNKS.append((_prod, tuple(_cur)))
        _prod = 1
        _cur = []
    _prod *= _p
    _cur.append(_p)
if _cur:
    CHUNKS.append((_prod, tuple(_cur)))
PRIM_100K = _tree_product([PRIM_1K] + [prod for prod, _ in CHUNKS])


# Pollard p-1 stage-1 exponents: product of prime powers <= B.
def _pm1_exp(bound):
    e = 1
    for p in PRIMES:
        if p > bound:
            break
        q = p
        while q * p <= bound:
            q *= p
        e *= q
    return e


_PM1_E400 = _pm1_exp(400)
_PM1_E100 = _pm1_exp(100)

# Deterministic Miller-Rabin tiers for n < 2^64 (published thresholds:
# each bound is the smallest strong pseudoprime to that base set).
_TIERS = (
    (2047, (2,)),
    (1373653, (2, 3)),
    (9080191, (31, 73)),
    (4759123141, (2, 7, 61)),
)
_BASES64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    if n <= 100000:
        return n in PRIME_SET
    if n % 2 == 0:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for bound, bases in _TIERS:
        if n < bound:
            break
    else:
        bases = _BASES64
    nm1 = n - 1
    for a in bases:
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


def _fermat(n):
    """Short Fermat search: finds p*q when p and q are close.

    The iteration budget scales with n: the reachable prime gap grows
    like sqrt(budget * sqrt(n)), and rho is cheap on smaller n, so
    smaller composites get a shorter search.
    """
    a = isqrt(n) + 1
    aa = a * a
    budget = 160 if n > 1 << 52 else 64
    for _ in range(budget):
        b2 = aa - n
        b = isqrt(b2)
        if b * b == b2:
            d = a - b
            return d if d > 1 else 0
        aa += 2 * a + 1
        a += 1
    return 0


def _pm1(n):
    g = gcd(pow(2, _PM1_E400, n) - 1, n)
    if 1 < g < n:
        return g
    if g == n:
        g = gcd(pow(2, _PM1_E100, n) - 1, n)
        if 1 < g < n:
            return g
        if g == n:
            g = gcd(pow(3, _PM1_E100, n) - 1, n)
            if 1 < g < n:
                return g
    return 0


def _rho(n):
    """Nontrivial factor of composite n: single-pass Brent rho.

    x stays pinned while y advances through a block of r steps, the
    product of (x - y) over the block is accumulated with deferred
    reduction, and one gcd per batch of 512 steps looks for the cycle
    closing modulo a hidden factor. Blocks double; a block that grows
    past 2^20 or a gcd that stays n through the step-by-step backtrack
    restarts the walk with the next polynomial constant.
    """
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = c + 2
        x = y
        r = 1
        q = 1
        g = 1
        ys = y
        restart = False
        while g == 1:
            k = 0
            while k < r:
                ys = y
                m = r - k
                if m > 512:
                    m = 512
                full = m & ~7
                for _ in range(0, full, 8):
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(m - full):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                if g != 1:
                    break
                k += m
            if g == 1:
                x = y
                r <<= 1
                if r > 1 << 20:
                    restart = True
                    break
        if restart:
            c += 1
            continue
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def _factor_rest(n, out):
    """Factor n, which is coprime to every prime <= 100000."""
    if n == 1:
        return
    if n < 10000000000:
        # Composite would need a factor <= sqrt(n) < 100000: prime.
        out[n] = out.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        _factor_rest(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    # Cube shortcut: the float root only proposes, integers decide.
    r = int(n ** (1.0 / 3.0))
    while (r + 1) * (r + 1) * (r + 1) <= n:
        r += 1
    while r * r * r > n:
        r -= 1
    if r > 1 and r * r * r == n:
        sub = {}
        _factor_rest(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 3 * e
        return
    d = 0
    if n > 1 << 40:
        d = _fermat(n)
        if d == 0:
            d = _pm1(n)
    if d == 0:
        d = _rho(n)
    _factor_rest(d, out)
    _factor_rest(n // d, out)


def _divide_out(n, p, out):
    cnt = 0
    while n % p == 0:
        n //= p
        cnt += 1
    out[p] = out.get(p, 0) + cnt
    return n


def _sigma_from_fac(fac):
    total = 1
    for p, e in fac.items():
        if e == 1:
            total *= p + 1
        elif e == 2:
            total *= p * p + p + 1
        elif e == 3:
            total *= p * p * p + p * p + p + 1
        else:
            total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def solve(xs):
    """Return sigma(x) for each x in xs (duplicates share work)."""
    facs = {}
    leftovers = {}
    for x in xs:
        if x in facs or x in leftovers:
            continue
        fac = {}
        n = x
        g = gcd(n, PRIM_1K)
        if g > 1:
            for p in PRIMES_1K:
                if g % p == 0:
                    n = _divide_out(n, p, fac)
                    g //= p
                    if g == 1:
                        break
        if n == 1:
            facs[x] = fac
        elif n < 1000000:
            # No factor <= 1000 and below 1000^2: prime.
            fac[n] = fac.get(n, 0) + 1
            facs[x] = fac
        else:
            leftovers[x] = (n, fac)
    if leftovers:
        # One batch gcd strips every prime factor <= 100000 from all
        # leftovers: with Q the product of the leftovers and
        # T = PRIM_100K mod Q, gcd(n, T mod n) == gcd(n, PRIM_100K).
        q = _tree_product([n for n, _ in leftovers.values()])
        t = PRIM_100K % q
        for x, (n, fac) in leftovers.items():
            g = gcd(n, t % n)
            if g > 1:
                for prod, primes in CHUNKS:
                    if gcd(g, prod) > 1:
                        for p in primes:
                            if g % p == 0:
                                n = _divide_out(n, p, fac)
                                g //= p
                                if g == 1:
                                    break
                        if g == 1:
                            break
            if n > 1:
                _factor_rest(n, fac)
            facs[x] = fac
    return [_sigma_from_fac(facs[x]) for x in xs]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in sorted(os.listdir(in_dir)):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = sorted(os.listdir(in_dir))[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        tokens = fh.read().split()
    count = int(tokens[0])
    xs = [int(tok) for tok in tokens[1 : 1 + count]]
    lines = [str(v) for v in solve(xs)]
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
