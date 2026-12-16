import os
from math import gcd, isqrt

_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_MASK64 = 0xFFFFFFFFFFFFFFFF
_PP_EXPS = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61)


def _build_chunks():
    limit = 1000
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = 0
    sieve[1] = 0
    i = 2
    while i * i <= limit:
        if sieve[i]:
            start = i * i
            sieve[start:limit + 1:i] = b"\x00" * ((limit - start) // i + 1)
        i += 1
    primes = [i for i in range(2, limit + 1) if sieve[i]]
    chunks = []
    prod = 1
    group = []
    for p in primes:
        if prod * p >= (1 << 62):
            chunks.append((prod, tuple(group)))
            prod = p
            group = [p]
        else:
            prod *= p
            group.append(p)
    if group:
        chunks.append((prod, tuple(group)))
    return tuple(chunks)


_CHUNKS = _build_chunks()


def _is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in _BASES:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def _seed_pair(n, attempt):
    mask = _MASK64
    z = (n + 0x9E3779B97F4A7C15 * (attempt + 1)) & mask
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & mask
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & mask
    z ^= z >> 31
    y = z % (n - 1) + 1
    z = (z + 0x9E3779B97F4A7C15) & mask
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & mask
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & mask
    z ^= z >> 31
    c = z % (n - 1) + 1
    if c == n - 2:
        c = 1
    return y, c


def _brent(n, budget=None, state=None):
    """Pollard-Brent rho. Returns (factor, None), or (None, state) when the
    step budget is exhausted; pass state back in to resume the same walk."""
    if n % 2 == 0:
        return 2, None
    if n % 3 == 0:
        return 3, None
    _gcd = gcd
    if state is None:
        attempt = 0
        y, c = _seed_pair(n, attempt)
        r = 1
        q = 1
        steps = 0
    else:
        attempt, y, c, r, q, steps = state
    while True:
        g = 1
        while g == 1:
            if budget is not None and steps >= budget:
                return None, (attempt, y, c, r, q, steps)
            x = y
            full = r // 16
            for _ in range(full):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r - full * 16):
                y = (y * y + c) % n
            steps += r
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                full = lim // 16
                for _ in range(full):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(lim - full * 16):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                steps += lim
                g = _gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = _gcd(x - ys, n)
                if g > 1:
                    break
        if g != n:
            return g, None
        attempt += 1
        y, c = _seed_pair(n, attempt)
        r = 1
        q = 1


_PM1 = None


def _pm1_chunks():
    """Chunked Pollard p-1 exponents in three phases: B1=2000, then the
    ratios extending the exponent to B1=6000 and B1=12000. Built lazily."""
    global _PM1
    if _PM1 is not None:
        return _PM1
    limit = 12000
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = 0
    sieve[1] = 0
    i = 2
    while i * i <= limit:
        if sieve[i]:
            start = i * i
            sieve[start:limit + 1:i] = b"\x00" * ((limit - start) // i + 1)
        i += 1
    primes = [i for i in range(2, limit + 1) if sieve[i]]

    def pp(p, lim):
        q = p
        while q * p <= lim:
            q *= p
        return q

    def chunkify(powers):
        built = []
        prod = 1
        prod_bits = 0
        group = []
        for q in powers:
            bits = q.bit_length()
            if prod_bits + bits > 512 and group:
                built.append((prod, tuple(group)))
                prod = q
                prod_bits = bits
                group = [q]
            else:
                prod *= q
                prod_bits += bits
                group.append(q)
        if group:
            built.append((prod, tuple(group)))
        return tuple(built)

    phase1 = []
    ext6000 = []
    ext12000 = []
    for p in primes:
        q2000 = pp(p, 2000) if p <= 2000 else 1
        q6000 = pp(p, 6000) if p <= 6000 else 1
        q12000 = pp(p, 12000)
        if p <= 2000:
            phase1.append(q2000)
        r = q6000 // q2000
        if r > 1:
            ext6000.append(r)
        r = q12000 // q6000
        if r > 1:
            ext12000.append(r)
    _PM1 = (chunkify(phase1), chunkify(ext6000), chunkify(ext12000))
    return _PM1


def _pm1(n, chunks, a):
    """One p-1 phase from base state a. Returns (factor, a, exhausted);
    exhausted means a == 1 (mod n), so later phases cannot split n."""
    _gcd = gcd
    for chunk, group in chunks:
        a_prev = a
        a = pow(a, chunk, n)
        g = _gcd(a - 1, n)
        if g == 1:
            continue
        if g == n:
            a = a_prev
            for qq in group:
                a = pow(a, qq, n)
                g = _gcd(a - 1, n)
                if 1 < g < n:
                    return g, a, False
                if g == n:
                    return None, a, True
            return None, a, True
        return g, a, False
    return None, a, a == 1


def _split(n):
    """Return a nontrivial factor of composite n: cheap p-1 first, a short
    Brent budget for small factors, p-1 extensions, then Brent to the end
    (resuming the budgeted walk, so no steps are repeated)."""
    bits = n.bit_length()
    if bits < 44:
        d, _ = _brent(n)
        return d
    chunks = _pm1_chunks()
    d, a, exh = _pm1(n, chunks[0], 2)
    if d is not None:
        return d
    d, state = _brent(n, budget=2048)
    if d is not None:
        return d
    if not exh:
        d, a, exh = _pm1(n, chunks[1], a)
        if d is not None:
            return d
    if bits >= 56:
        d, state = _brent(n, budget=state[5] + 4096, state=state)
        if d is not None:
            return d
        if not exh:
            d, a, exh = _pm1(n, chunks[2], a)
            if d is not None:
                return d
    d, _ = _brent(n, state=state)
    return d


def _perfect_power(n, bits):
    """Return (root, exp) if n is a perfect odd prime power, else None.
    Float roots only propose candidates; every hit is verified exactly."""
    for e in _PP_EXPS:
        if e >= bits:
            break
        r = round(n ** (1.0 / e))
        for cand in (r - 2, r - 1, r, r + 1, r + 2):
            if cand >= 2 and pow(cand, e) == n:
                return cand, e
    return None


def _sigma(n):
    if n == 1:
        return 1
    factors = {}
    m = n
    prime_remainder = False
    _gcd = gcd
    for prod, primes in _CHUNKS:
        if m == 1:
            break
        p0 = primes[0]
        if p0 * p0 > m:
            prime_remainder = True
            break
        if _gcd(m, prod) == 1:
            continue
        for p in primes:
            if p * p > m:
                prime_remainder = True
                break
            if m % p == 0:
                cnt = 0
                while m % p == 0:
                    m //= p
                    cnt += 1
                factors[p] = cnt
                if m == 1:
                    break
        if prime_remainder or m == 1:
            break
    if m > 1:
        if prime_remainder:
            factors[m] = factors.get(m, 0) + 1
        else:
            stack = [(m, 1)]
            _isqrt = isqrt
            while stack:
                cur, mult = stack.pop()
                if cur == 1:
                    continue
                r = _isqrt(cur)
                if r * r == cur:
                    stack.append((r, mult * 2))
                    continue
                if _is_prime(cur):
                    factors[cur] = factors.get(cur, 0) + mult
                    continue
                pp = _perfect_power(cur, cur.bit_length())
                if pp is not None:
                    root, e = pp
                    stack.append((root, mult * e))
                    continue
                d = _split(cur)
                stack.append((d, mult))
                stack.append((cur // d, mult))
    result = 1
    for p, e in factors.items():
        s = 1
        term = 1
        for _ in range(e):
            term *= p
            s += term
        result *= s
    return result


def main():
    input_dir = os.environ.get('MAKEFUN_INPUT_DIR') or '/input'
    output_dir = os.environ.get('MAKEFUN_OUTPUT_DIR') or '/output'
    names = [name for name in os.listdir(input_dir) if name.endswith(".in")]
    names.sort()
    name = names[0]
    with open(os.path.join(input_dir, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    if not nums:
        out_lines = []
    else:
        count = nums[0]
        xs = nums[1:1 + count]
        cache = {}
        cache_get = cache.get
        sigma = _sigma
        out_lines = []
        append = out_lines.append
        for x in xs:
            v = cache_get(x)
            if v is None:
                v = sigma(x)
                cache[x] = v
            append(str(v))
    os.makedirs(output_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(output_dir, out_name), "wb") as f:
        if out_lines:
            f.write(("\n".join(out_lines) + "\n").encode())
        else:
            f.write(b"")


if __name__ == "__main__":
    main()
