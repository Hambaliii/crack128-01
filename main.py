import os
from math import gcd, isqrt


def _collect_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = 0
    sieve[1] = 0
    step = 2
    while step * step <= limit:
        if sieve[step]:
            start = step * step
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
        step += 1
    return [value for value in range(2, limit + 1) if sieve[value]]


_ALL_SMALL = _collect_primes(1000)
_FIRST_BAND = [p for p in _ALL_SMALL if p <= 47]
_SECOND_BAND = [p for p in _ALL_SMALL if p >= 53]

_PRODUCT_FIRST = 1
for _p in _FIRST_BAND:
    _PRODUCT_FIRST *= _p

_PRODUCT_SECOND = 1
for _p in _SECOND_BAND:
    _PRODUCT_SECOND *= _p

_POWER_EXPONENTS = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61)
_BATCH_WIDTH = 256
_RESTART_CEILING = 1 << 19


def _prime_check(candidate):
    if candidate < 2:
        return False
    if candidate % 2 == 0:
        return candidate == 2
    if candidate % 3 == 0:
        return candidate == 3

    shifted = candidate - 1
    twos = (shifted & -shifted).bit_length() - 1
    odd_part = shifted >> twos

    if candidate < 2152302898747:
        witnesses = (2, 3, 5, 7, 11)
    else:
        witnesses = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

    for witness in witnesses:
        base = witness % candidate
        if base == 0:
            continue
        probe = pow(base, odd_part, candidate)
        if probe == 1 or probe == candidate - 1:
            continue
        survived = False
        for _ in range(twos - 1):
            probe = (probe * probe) % candidate
            if probe == candidate - 1:
                survived = True
                break
        if not survived:
            return False
    return True


def _integer_root(number, degree):
    if degree == 2:
        return isqrt(number)
    estimate = int(round(number ** (1.0 / degree)))
    if estimate < 1:
        estimate = 1
    while pow(estimate + 1, degree) <= number:
        estimate += 1
    while pow(estimate, degree) > number:
        estimate -= 1
    return estimate


def _power_split(number):
    residue9 = number % 9
    for degree in _POWER_EXPONENTS:
        if (1 << degree) > number:
            break
        if degree % 2 == 1 and degree % 3 == 0:
            if residue9 not in (0, 1, 8):
                continue
        root = _integer_root(number, degree)
        if root >= 2 and pow(root, degree) == number:
            return root, degree
    return None


def _brent_divisor(number):
    if number % 2 == 0:
        return 2
    if number % 3 == 0:
        return 3

    polynomial_shift = 1
    while True:
        walker = 2
        anchor = walker
        checkpoint = walker
        found = 1
        span = 1
        product = 1

        while found == 1:
            anchor = walker
            remaining = span
            while remaining >= 8:
                walker = (walker * walker + polynomial_shift) % number
                walker = (walker * walker + polynomial_shift) % number
                walker = (walker * walker + polynomial_shift) % number
                walker = (walker * walker + polynomial_shift) % number
                walker = (walker * walker + polynomial_shift) % number
                walker = (walker * walker + polynomial_shift) % number
                walker = (walker * walker + polynomial_shift) % number
                walker = (walker * walker + polynomial_shift) % number
                remaining -= 8
            while remaining:
                walker = (walker * walker + polynomial_shift) % number
                remaining -= 1

            travelled = 0
            while travelled < span and found == 1:
                checkpoint = walker
                take = span - travelled
                if take > _BATCH_WIDTH:
                    take = _BATCH_WIDTH
                left = take
                while left >= 8:
                    walker = (walker * walker + polynomial_shift) % number
                    product = product * abs(anchor - walker) % number
                    walker = (walker * walker + polynomial_shift) % number
                    product = product * abs(anchor - walker) % number
                    walker = (walker * walker + polynomial_shift) % number
                    product = product * abs(anchor - walker) % number
                    walker = (walker * walker + polynomial_shift) % number
                    product = product * abs(anchor - walker) % number
                    walker = (walker * walker + polynomial_shift) % number
                    product = product * abs(anchor - walker) % number
                    walker = (walker * walker + polynomial_shift) % number
                    product = product * abs(anchor - walker) % number
                    walker = (walker * walker + polynomial_shift) % number
                    product = product * abs(anchor - walker) % number
                    walker = (walker * walker + polynomial_shift) % number
                    product = product * abs(anchor - walker) % number
                    left -= 8
                while left:
                    walker = (walker * walker + polynomial_shift) % number
                    product = product * abs(anchor - walker) % number
                    left -= 1
                found = gcd(product, number)
                travelled += take

            span <<= 1
            if span > _RESTART_CEILING:
                break

        if found == number:
            while True:
                checkpoint = (checkpoint * checkpoint + polynomial_shift) % number
                found = gcd(abs(anchor - checkpoint), number)
                if found > 1:
                    break

        if 1 < found < number:
            return found
        polynomial_shift += 1


def _factorise(original):
    collected = []
    rest = original

    if gcd(rest, _PRODUCT_FIRST) > 1:
        for prime in _FIRST_BAND:
            while rest % prime == 0:
                collected.append(prime)
                rest //= prime
            if rest == 1:
                break

    if rest == 1:
        collected.sort()
        return collected

    if rest < 2809:
        collected.append(rest)
        collected.sort()
        return collected

    if gcd(rest, _PRODUCT_SECOND) > 1:
        for prime in _SECOND_BAND:
            if prime * prime > rest:
                break
            while rest % prime == 0:
                collected.append(prime)
                rest //= prime
            if rest == 1:
                break

    if rest == 1:
        collected.sort()
        return collected

    pending = [rest]
    while pending:
        chunk = pending.pop()
        if chunk == 1:
            continue
        if chunk < 1000000:
            collected.append(chunk)
            continue
        if _prime_check(chunk):
            collected.append(chunk)
            continue
        split = _power_split(chunk)
        if split is not None:
            root, degree = split
            pending.extend([root] * degree)
            continue
        divisor = _brent_divisor(chunk)
        pending.append(divisor)
        pending.append(chunk // divisor)

    collected.sort()
    return collected


def main():
    source_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    target_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"

    names = sorted(name for name in os.listdir(source_dir) if name.endswith(".in"))
    chosen = names[0]
    stem = chosen[:-3]

    with open(os.path.join(source_dir, chosen), "rb") as handle:
        tokens = handle.read().split()

    if not tokens:
        values = []
    else:
        count = int(tokens[0])
        values = [int(token) for token in tokens[1:1 + count]]

    memo = {}
    lines = []
    for value in values:
        if value not in memo:
            memo[value] = " ".join(str(factor) for factor in _factorise(value))
        lines.append(memo[value])

    os.makedirs(target_dir, exist_ok=True)
    with open(os.path.join(target_dir, stem + ".out"), "w") as handle:
        for line in lines:
            handle.write(line)
            handle.write("\n")


if __name__ == "__main__":
    main()
