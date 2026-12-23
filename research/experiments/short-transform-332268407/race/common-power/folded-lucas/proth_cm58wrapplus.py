"""Prime factors p with small odd part of p+1 on the quadratic list."""

from hashlib import sha256
from math import ceil, gcd, log, log1p
from time import process_time

from flint import ctx, fmpz

from proth_cm58wrapcipolla import FIRST, M, MASK_HASH as PRIOR_HASH, N as PRIOR_N, SIZE
from proth_cm58wrapcipolla import mask as prior

LIMIT = 1 << 16
U = (M - 1) // 2
SQUARES = {j * j % 29 for j in range(1, 29)}
N = 12_823_799
MASK_HASH = "8f44f1ff899a711e5f39d703c64d165ffa47d5b7ed7b77b0093020d55d0d84cc"
WITNESS_HASH = "b587f1f96cb81ba69edd075266434bf06ce83047637abdefd681bcf42ccf10ac"


def prime_band():
    """Fix the valuation first, including the upper endpoint p+1=2^64."""
    pairs = 0
    primes = []
    for b in range(11, 65):
        lower = (((SIZE + 1) >> b) + 1) | 1
        upper = min(LIMIT - 1, 1 << (64 - b))
        for a in range(lower, upper + 1, 2):
            p = (a << b) - 1
            pairs += 1
            if fmpz(p).is_prime():
                primes.append(p)
    assert pairs == 38 * (LIMIT // 2)
    return pairs, primes


def check_band(primes):
    """Enumerate by odd part and check the entire prime list."""
    other = []
    for a in range(1, LIMIT, 2):
        width = (a - 1).bit_length()
        for b in range(27 - width, 65 - width):
            p = (a << b) - 1
            assert SIZE < p < 1 << 64
            if fmpz(p).is_prime():
                other.append(p)
    assert sorted(other) == sorted(primes)


def roots(primes, check):
    eligible = 0
    incidences = []
    for p in primes:
        assert p % 8 == 7
        split = p % 29 not in SQUARES
        if check:
            assert split == (fmpz(-58).jacobi(p) == 1)
        if not split:
            continue
        eligible += 1
        target = -pow(29 * pow(2, M, p), -1, p) % p
        root = pow(target, (p + 1) // 4, p)
        assert root * root % p == target
        if check:
            # Use the built-in root of -58 and an independently reduced scale.
            radical = pow(-58, (p + 1) // 4, p)
            other = radical * pow(58, -1, p) * pow(2, -U, p) % p
            assert other in (root, p - root)
        inverse = pow(6, -1, p)
        for residue in (root, -root):
            i = (residue - FIRST) * inverse % p
            if i < SIZE:
                assert (1 + 58 * (FIRST + 6 * i)**2 * pow(4, U, p)) % p == 0
                incidences.append((p, i))
    return eligible, sorted(incidences)


def trace(t, exponent, modulus):
    """V_j = z^j + z^(-j), given z + z^(-1) = t."""
    left, right = 2, t
    for bit in bin(exponent)[2:]:
        middle = (left * right - t) % modulus
        if bit == "0":
            left, right = (left * left - 2) % modulus, middle
        else:
            left, right = middle, (right * right - 2) % modulus
    return left


def proof_trace(p):
    """Certify p by a trace having exact order p+1 at every prime divisor."""
    parts = [2]
    odd = (p + 1) // ((p + 1) & -(p + 1))
    assert odd < LIMIT
    divisor = 3
    while divisor * divisor <= odd:
        if odd % divisor == 0:
            parts.append(divisor)
            while odd % divisor == 0:
                odd //= divisor
        divisor += 2
    if odd > 1:
        parts.append(odd)
    for t in range(3, p):
        if trace(t, p + 1, p) != 2:
            continue
        if all(gcd(trace(t, (p + 1) // q, p) - 2, p) == 1 for q in parts):
            return t
    raise AssertionError(p)


def high_exponents():
    """Exclude the top tail by the two size inequalities and a short residue check."""
    assert 29 * (FIRST + 6 * (SIZE - 1))**2 + 1 < 3 << 61
    assert 72_927 > 16 * (M // 72_927) + 46
    exponents = range(72_700, 72_927)
    pairs = [divmod(M, b) for b in exponents]
    assert min(r for q, r in pairs) >= 907
    assert min(b - r for b, (q, r) in zip(exponents, pairs)) >= 907
    assert max(16 * (q - 1) - b for b, (q, r) in zip(exponents, pairs)) == 388
    powers = sorted({q for q, r in pairs})
    assert powers == list(range(4555, 4570))
    modulus = 1 << 448
    least = modulus
    for a in range(1, LIMIT, 2):
        residue = -pow(a, powers[0], modulus) % modulus
        for _ in powers:
            least = min(least, residue)
            residue = residue * a % modulus
    assert least > 1 << 390
    print("Upper band, quotients, minimum residue bits",
          len(exponents), len(powers), least.bit_length())


def extend(live, check=False):
    assert len(live) == SIZE and sha256(live).hexdigest() == PRIOR_HASH
    start = process_time()
    pairs, primes = prime_band()
    ready = process_time()
    eligible, incidences = roots(primes, check)
    solved = process_time()
    fresh = []
    for p, i in incidences:
        if live[i]:
            live[i] = 0
            fresh.append((i, p))
    remaining = live.count(1)
    digest = sha256(live).hexdigest()
    assert remaining == PRIOR_N - len(fresh) == N and digest == MASK_HASH
    if check:
        check_band(primes)
        high_exponents()
        tests = ceil(log(0.5) / log1p(-1.78825 / remaining))
        witnesses = {p for i, p in fresh}
        assert (pairs, len(primes), eligible) == (1_245_184, 84_587, 42_392)
        assert len(incidences) == len({i for p, i in incidences}) == 4_749
        assert len({p for p, i in incidences}) == 3_420
        assert (len(fresh), len(witnesses)) == (865, 812)
        print("Pairs, primes, eligible primes", pairs, len(primes), eligible)
        print("Incidences, distinct indices, distinct primes", len(incidences),
              len({i for p, i in incidences}), len({p for p, i in incidences}))
        print("Fresh, distinct witnesses, maximum trace", len(fresh), len(witnesses),
              max(proof_trace(p) for p in witnesses))
        print("First, last, largest", min(fresh), max(fresh), max(fresh, key=lambda t: t[1]))
        witness_bytes = b"".join(i.to_bytes(4, "little") + p.to_bytes(8, "little")
                                 for i, p in sorted(fresh))
        assert sha256(witness_bytes).hexdigest() == WITNESS_HASH
        print("Witness SHA-256", sha256(witness_bytes).hexdigest())
        print("Remaining, excluded, SHA-256", remaining, SIZE - remaining, digest)
        print("Tests and T4-years", tests, ((tests + 1) * 2300000 + 1000) / 31536000)
        print("CPU prime band, roots, checking", ready - start, solved - ready,
              process_time() - solved)
    return live


def mask():
    return extend(prior())


if __name__ == "__main__":
    ctx.threads = 1
    started = process_time()
    extend(prior(), check=True)
    print("Total CPU", process_time() - started)
