import os
from math import gcd, isqrt


def _sieve(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for cand in range(2, isqrt(limit) + 1):
        if flags[cand]:
            step = cand
            start = cand * cand
            flags[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(2, limit + 1) if flags[i]]


_ALL_PRIMES = _sieve(1000)
_SMALL_TIER = [p for p in _ALL_PRIMES if p <= 47]
_BIG_TIER = [p for p in _ALL_PRIMES if p >= 53]

_PROD_SMALL = 1
for _p in _SMALL_TIER:
    _PROD_SMALL *= _p
_PROD_BIG = 1
for _p in _BIG_TIER:
    _PROD_BIG *= _p

_MR_SMALL_CHECK = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
_MR_FULL = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_POWER_EXPONENTS = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61)

# Residue prefilter for perfect powers: for each odd exponent pick a small
# modulus whose e-th power residues cover the smallest fraction of classes.
# Sets are built by brute force at import, so rejection is exact: a value
# whose residue is outside the set cannot be an e-th power.
_POWER_FILTER = {}
for _e in _POWER_EXPONENTS[1:]:
    _best = None
    for _m in (9, 7, 11, 13, 17, 19, 29, 31, 37, 41, 43, 47):
        _res = frozenset(pow(_i, _e, _m) for _i in range(_m))
        _frac = len(_res) / _m
        if _best is None or _frac < _best[0]:
            _best = (_frac, _m, _res)
    _POWER_FILTER[_e] = (_best[1], _best[2])


def looks_prime(value):
    if value < 2:
        return False
    if value & 1 == 0:
        return value == 2
    if value % 3 == 0:
        return value == 3
    odd_part = value - 1
    twos = (odd_part & -odd_part).bit_length() - 1
    odd_part >>= twos
    if value < 2047:
        bases = (2,)
    elif value < 1373653:
        bases = (2, 3)
    elif value < 9080191:
        bases = (31, 73)
    elif value < 25326001:
        bases = (2, 3, 5)
    elif value < 3215031751:
        bases = (2, 3, 5, 7)
    elif value < 4759123141:
        bases = (2, 7, 61)
    elif value < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif value < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = _MR_FULL
    for base in bases:
        a = base % value
        if a == 0:
            continue
        x = pow(a, odd_part, value)
        if x == 1 or x == value - 1:
            continue
        for _ in range(twos - 1):
            x = (x * x) % value
            if x == value - 1:
                break
        else:
            return False
    return True


def exact_power(value):
    max_exp = value.bit_length() - 1
    for exp in _POWER_EXPONENTS:
        if exp > max_exp:
            break
        if exp == 2:
            root = isqrt(value)
            if root * root == value:
                return root, 2
            continue
        mod, residues = _POWER_FILTER[exp]
        if value % mod not in residues:
            continue
        root = int(value ** (1.0 / exp))
        if root < 2:
            root = 2
        while pow(root + 1, exp) <= value:
            root += 1
        while pow(root, exp) > value:
            root -= 1
        if pow(root, exp) == value:
            return root, exp
    return None


def brent_split(value):
    if value & 1 == 0:
        return 2
    if value % 3 == 0:
        return 3
    _gcd = gcd
    v = value
    shift = 1
    while True:
        walker = 2
        anchor = walker
        saved = walker
        divisor = 1
        window = 1
        while divisor == 1:
            anchor = walker
            # Advance phase, unrolled 8x: loop overhead is a visible
            # fraction of a step at 63-bit operand sizes.
            remaining = window
            while remaining >= 8:
                walker = (walker * walker + shift) % v
                walker = (walker * walker + shift) % v
                walker = (walker * walker + shift) % v
                walker = (walker * walker + shift) % v
                walker = (walker * walker + shift) % v
                walker = (walker * walker + shift) % v
                walker = (walker * walker + shift) % v
                walker = (walker * walker + shift) % v
                remaining -= 8
            for _ in range(remaining):
                walker = (walker * walker + shift) % v
            consumed = 0
            while consumed < window and divisor == 1:
                saved = walker
                take = window - consumed
                if take > 256:
                    take = 256
                # Difference product, reduced mod v once per 8 steps
                # (gcd with v is unchanged by reduction).
                batch_prod = 1
                remaining = take
                while remaining >= 8:
                    walker = (walker * walker + shift) % v
                    batch_prod *= anchor - walker
                    walker = (walker * walker + shift) % v
                    batch_prod *= anchor - walker
                    walker = (walker * walker + shift) % v
                    batch_prod *= anchor - walker
                    walker = (walker * walker + shift) % v
                    batch_prod *= anchor - walker
                    walker = (walker * walker + shift) % v
                    batch_prod *= anchor - walker
                    walker = (walker * walker + shift) % v
                    batch_prod *= anchor - walker
                    walker = (walker * walker + shift) % v
                    batch_prod *= anchor - walker
                    walker = (walker * walker + shift) % v
                    batch_prod *= anchor - walker
                    batch_prod %= v
                    remaining -= 8
                for _ in range(remaining):
                    walker = (walker * walker + shift) % v
                    batch_prod = batch_prod * (anchor - walker) % v
                divisor = _gcd(batch_prod, v)
                consumed += 256
            window <<= 1
            if window > 1 << 19 and divisor == 1:
                # Tail trim: a factor below 2^32 needs ~2^17 steps on a
                # typical polynomial; past 2^19 the polynomial is unlucky
                # and restarting beats grinding on.
                break
        if divisor == v:
            divisor = 1
            while divisor == 1:
                saved = (saved * saved + shift) % v
                divisor = _gcd(anchor - saved, v)
        if divisor != v and divisor != 1:
            return divisor
        shift += 1


def factor_one(original):
    collected = []
    rest = original
    if gcd(rest, _PROD_SMALL) > 1:
        for p in _SMALL_TIER:
            if rest == 1:
                break
            while rest % p == 0:
                collected.append(p)
                rest //= p
    if rest == 1:
        return collected
    if rest < 2809:
        collected.append(rest)
        return collected
    if gcd(rest, _PROD_BIG) > 1:
        for p in _BIG_TIER:
            if p * p > rest:
                break
            while rest % p == 0:
                collected.append(p)
                rest //= p
            if rest == 1:
                break
    if rest == 1:
        return collected
    pending = [rest]
    while pending:
        chunk = pending.pop()
        if chunk == 1:
            continue
        if chunk < 1000000:
            collected.append(chunk)
            continue
        if looks_prime(chunk):
            collected.append(chunk)
            continue
        power = exact_power(chunk)
        if power is not None:
            base_root, multiplicity = power
            for _ in range(multiplicity):
                pending.append(base_root)
            continue
        piece = brent_split(chunk)
        pending.append(piece)
        pending.append(chunk // piece)
    collected.sort()
    return collected


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    in_name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            in_name = entry
            break
    with open(os.path.join(in_dir, in_name), "rb") as handle:
        tokens = handle.read().split()
    count = int(tokens[0])
    numbers = [int(tok) for tok in tokens[1:1 + count]]
    cache = {}
    lines = []
    for num in numbers:
        hit = cache.get(num)
        if hit is None:
            hit = " ".join(str(f) for f in factor_one(num))
            cache[num] = hit
        lines.append(hit)
    os.makedirs(out_dir, exist_ok=True)
    out_name = in_name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as handle:
        handle.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
