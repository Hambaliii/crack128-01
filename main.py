import os
from math import gcd, isqrt


def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            step = i
            start = i * i
            bs[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(limit + 1) if bs[i]]


_SMALL_PRIMES = _sieve(1000)

# Two-level primorials: level 1 = primes <= 47 (covers most small factors),
# level 2 = primes 53..1000 in one product. One gcd per level.
_L1_PRIMES = [p for p in _SMALL_PRIMES if p <= 47]
_L2_PRIMES = [p for p in _SMALL_PRIMES if p > 47]
_L1_PROD = 1
for _p in _L1_PRIMES:
    _L1_PROD *= _p
_L2_PROD = 1
for _p in _L2_PRIMES:
    _L2_PROD *= _p

# Deterministic Miller-Rabin base sets by size (all valid for n < 2^64).
_MR_SMALL = (2, 7, 61)                 # n < 4,759,123,141
_MR_MID = (2, 3, 5, 7, 11, 13, 17)     # n < 341,550,071,728,321
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# Prime exponents up to 61 for the perfect-power test.
_PP_EXPONENTS = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61)


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    if n % 3 == 0:
        return n == 3
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = _MR_SMALL
    elif n < 341550071728321:
        bases = _MR_MID
    else:
        bases = _MR_BASES
    for a in bases:
        if a >= n:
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


def _iroot(n, k):
    if k == 2:
        return isqrt(n)
    r = int(round(n ** (1.0 / k)))
    if r < 1:
        r = 1
    while pow(r + 1, k) <= n:
        r += 1
    while pow(r, k) > n:
        r -= 1
    return r


def perfect_power(n):
    # Returns (root, k) with root**k == n and k prime, or None.
    for k in _PP_EXPONENTS:
        if (1 << k) > n:
            break
        r = _iroot(n, k)
        if r >= 2 and pow(r, k) == n:
            return r, k
    return None


def pollard_brent(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    g_local = gcd
    batch = 128
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = 0
        ys = 0
        while g == 1:
            x = y
            rr = r
            while rr >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rr -= 8
            while rr:
                y = (y * y + c) % n
                rr -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > batch:
                    lim = batch
                ll = lim
                while ll >= 4:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    ll -= 4
                while ll:
                    y = (y * y + c) % n
                    q *= x - y
                    ll -= 1
                q %= n
                g = g_local(q, n)
                k += batch
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                diff = x - ys
                if diff < 0:
                    diff = -diff
                g = g_local(diff, n)
            if g == n:
                c += 1
                continue
        return g


def _factor_rest(n, out, first_composite=False, first_not_pp=False):
    # Every m here divides a remainder coprime to all primes <= 1000, so
    # m < 1000**2 must be prime.
    stack = [n]
    first = True
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m < 1000000:
            out.append(m)
            first = False
            continue
        if first and first_composite:
            pass
        elif is_prime(m):
            out.append(m)
            first = False
            continue
        if first and first_not_pp:
            pass
        else:
            pp = perfect_power(m)
            if pp is not None:
                root, k = pp
                stack.extend([root] * k)
                first = False
                continue
        first = False
        d = pollard_brent(m)
        stack.append(d)
        stack.append(m // d)


def _strip_small(x):
    res = []
    n = x
    if gcd(n, _L1_PROD) > 1:
        for p in _L1_PRIMES:
            while n % p == 0:
                res.append(p)
                n //= p
            if n == 1:
                return res, n
    if n < 2809:  # 53^2: coprime to primes <= 47 and too small to be composite
        return res, n
    if gcd(n, _L2_PROD) > 1:
        for p in _L2_PRIMES:
            if p * p > n:
                break
            while n % p == 0:
                res.append(p)
                n //= p
            if n == 1:
                break
    return res, n


def _factor_remainder(n):
    # n is a known-composite, non-perfect-power remainder (pre-checked).
    out = []
    _factor_rest(n, out, first_composite=True, first_not_pp=True)
    return out


def _usable_cpus():
    try:
        return len(os.sched_getaffinity(0))
    except Exception:
        return os.cpu_count() or 1


def solve_all(nums):
    cache = {}
    hard = []  # (x, remainder, small_factors)
    for x in nums:
        if x in cache:
            continue
        small, rem = _strip_small(x)
        if rem == 1:
            small.sort()
            cache[x] = small
        elif rem < 1000000 or is_prime(rem):
            small.append(rem)
            small.sort()
            cache[x] = small
        else:
            hard.append((x, rem, small))
            cache[x] = None

    if hard:
        # Perfect powers factor instantly; handle them serially and keep
        # only genuine rho work for the pool decision.
        rho_items = []
        for x, rem, small in hard:
            pp = perfect_power(rem)
            if pp is not None:
                root, k = pp
                root_factors = []
                _factor_rest(root, root_factors)
                res = small + root_factors * k
                res.sort()
                cache[x] = res
            else:
                rho_items.append((x, rem, small))
        if rho_items:
            remainders = [rem for _, rem, _ in rho_items]
            factored = None
            workers = _usable_cpus()
            # Estimated rho iterations ~ 2**(bit_length/4) per remainder.
            # Pool only when serial work would threaten the wall budget;
            # serial execution has lower CPU overhead otherwise.
            est_iters = sum(1 << (rem.bit_length() // 4) for rem in remainders)
            if est_iters > 400000 and workers >= 2 and len(rho_items) >= 4:
                try:
                    import multiprocessing as mp

                    # Longest-processing-time first: start big remainders
                    # early so no worker idles on a long tail.
                    order = sorted(range(len(remainders)),
                                   key=lambda i: remainders[i].bit_length(),
                                   reverse=True)
                    ctx = mp.get_context("fork")
                    with ctx.Pool(processes=min(workers, len(rho_items))) as pool:
                        done = pool.map(_factor_remainder,
                                        [remainders[i] for i in order],
                                        chunksize=1)
                    factored = [None] * len(remainders)
                    for pos, i in enumerate(order):
                        factored[i] = done[pos]
                except Exception:
                    factored = None
            if factored is None:
                factored = [_factor_remainder(rem) for rem in remainders]
            for (x, _rem, small), rest in zip(rho_items, factored):
                res = small + rest
                res.sort()
                cache[x] = res

    return [cache[x] for x in nums]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"

    in_name = None
    for name in os.listdir(in_dir):
        if name.endswith(".in"):
            in_name = name
            break
    if in_name is None:
        return
    stem = in_name[:-3]

    with open(os.path.join(in_dir, in_name), "rb") as fh:
        data = fh.read().split()
    if not data:
        return
    count = int(data[0])
    nums = [int(tok) for tok in data[1:1 + count]]

    lines = []
    for facs in solve_all(nums):
        lines.append(" ".join(str(f) for f in facs))

    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
        fh.write("\n".join(lines))
        if lines:
            fh.write("\n")


if __name__ == "__main__":
    main()
