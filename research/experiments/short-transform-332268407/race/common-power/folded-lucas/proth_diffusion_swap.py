"""Check which odd-coordinate swaps can cancel a center contribution."""

from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_partial import primitive_triples
from proth_eta import COUNT, EXPONENT
from proth_eta_inverse import small_primes


K = (EXPONENT - 1) // 2
MAX_H = 3 * COUNT - 1
BLOCK = 1 << 20
PRIMES = tuple(q for q in small_primes(139) if q > 2)
SQUARES = {q: {i * i % q for i in range(q)} for q in PRIMES}


def tiny():
    """Compare the swap decomposition to direct counts on small Proth inputs."""
    inputs = levels = raw_errors = pair_errors = 0
    for n in range(17, 20_000, 24):
        m = ((n - 1) & (1 - n)).bit_length() - 1
        if n - 1 >= 1 << (2 * m):
            continue
        prime = int(fmpz(n).is_prime())
        rows = [(r, u, v) for u, v, r in primitive_triples(n + 1)]
        assert all(v % 4 == 0 for r, u, v in rows)
        assert sum(r == 1 and gcd(u, v) == 1 for r, u, v in rows) % 2 == prime
        raw_bits = []
        for j in range(2, m):
            modulus = 1 << j
            kept = [(r, u, v) for r, u, v in rows if (r * r - 1) % modulus == 0]
            paired = {(r, u, v) for r, u, v in kept if (u * u - 1) % modulus == 0}
            assert paired == {(r, u, v) for r, u, v in kept if v * v % modulus == 0}
            assert paired == {(u, r, v) for r, u, v in paired}
            if j <= 4:
                assert len(paired) == len(kept)
            raw = len(kept) % 2
            assert raw == (len(kept) - len(paired) + sum(r == u for r, u, v in paired)) % 2
            coprime = {(r, u, v) for r, u, v in kept if gcd(u, v) == 1}
            unpaired = sum(r == u or (u, r, v) not in coprime for r, u, v in coprime)
            assert len(coprime) % 2 == unpaired % 2
            if (modulus // 2 - 1)**2 > n:
                assert all(r == 1 for r, u, v in kept) and len(coprime) % 2 == prime
            raw_errors += raw != prime
            pair_errors += unpaired % 2 != prime
            raw_bits.append(raw)
            levels += 1
        if n == 449:
            assert raw_bits == [0, 0, 0, 1] and kept == [(1, 7, 20)]
        if n == 641:
            assert raw_bits == [0, 0, 1, 0, 1]
        inputs += 1
    assert (inputs, levels) == (67, 354)
    print("Small inputs, levels and disagreements with primality for the two counts",
          inputs, levels, raw_errors, pair_errors)


def periodic(mask, period):
    """Repeat a modulus-sized bit mask, allowing a final cyclic offset."""
    while period < BLOCK + PRIMES[-1]:
        mask |= mask << period
        period *= 2
    return mask & ((1 << (BLOCK + PRIMES[-1])) - 1)


def survivors(first, stop, tests):
    """Intersect periodic square conditions over [first, stop) in bounded blocks."""
    for low in range(first, stop, BLOCK):
        keep = (1 << min(BLOCK, stop - low)) - 1
        for q, mask, offset in tests:
            keep &= mask >> ((low + offset) % q)
            if keep == 0:
                break
        while keep:
            yield low + (keep & -keep).bit_length() - 1
            keep &= keep - 1


def max_root(h, e):
    """Floor of sqrt(2h) times 2^(-e)."""
    return isqrt(2 * h << max(-2 * e, 0)) >> max(e, 0)


def progression():
    """Share one mask per prime across every admissible multiplier and root."""
    masks = {}
    for q in PRIMES[1:]:
        mask = sum(1 << i for i in range(q) if 6 * i % q in SQUARES[q])
        masks[q] = periodic(mask, q)
    hits = []
    checked = 0
    assert max_root(MAX_H, 16) == 0
    for e in range(8, 16, 2):
        bound = max_root(MAX_H, e)
        for a in range(-bound, bound + 1):
            if a % 8 != 1 or a % 3 == 2:
                continue
            base = a * a << (2 * e - 1)
            first = (base + int(a < 0)) // 3
            tests = []
            for q, mask in masks.items():
                coefficient = pow(2, K - e, q)
                offset = ((2 - base) * coefficient + a) * pow(3 * coefficient, -1, q) % q
                tests.append((q, mask, offset))
                # Check the shift directly against n - u² at every residue.
                u = 1 - a * pow(2, K + e, q)
                step = pow(2, EXPONENT, q)
                for i in range(q):
                    direct = (1 + (2 + 3 * i) * step - u * u) % q in SQUARES[q]
                    assert direct == (6 * (i + offset) % q in SQUARES[q])
            checked += COUNT - first
            for i in survivors(first, COUNT, tests):
                h = 2 + 3 * i
                assert h == base and a > 0 and isqrt(a)**2 == a
                assert EXPONENT + 2 * e - 1 == 2 + 4 * ((K + e - 1) // 2)
                hits.append((e, a, h))
    assert checked == 819_844_441
    assert hits == [(8, 1, 32768), (8, 25, 20480000), (8, 49, 78675968),
                    (10, 1, 524288), (12, 1, 8388608), (14, 1, 134217728)]
    print("Progression tests and exceptional (e, a, h)", checked, hits)


def first_center():
    """At h=29 use the quadratic square condition in a=1+8i directly."""
    h = 29
    checked = 0
    assert max_root(h, 4) == 0
    for e in range(-24, 4, 2):
        bound = max_root(h, e)
        first = -((bound + 1) // 8)
        stop = (bound - 1) // 8 + 1
        checked += stop - first
        tests = []
        for q in PRIMES:
            constant = h * pow(2, K - e, q)
            quadratic = pow(2, K + e - 1, q)
            step = pow(2, K + e, q)
            n = 1 + h * pow(2, EXPONENT, q)
            mask = 0
            for i in range(q):
                a = 1 + 8 * i
                square = (a + constant - a * a * quadratic) % q in SQUARES[q]
                assert square == ((n - (1 - a * step)**2) % q in SQUARES[q])
                if square:
                    mask |= 1 << i
            tests.append((q, periodic(mask, q), 0))
        assert not list(survivors(first, stop, tests))
    assert checked == 42_590_489
    print("Center tests at h=29 and survivors", checked, 0)


def both_roots():
    """Count all possible ordered swaps at h=29, j=K-9 via residue masks."""
    h = 29
    e = -10
    bound = max_root(h, e)
    size = 2 * bound + 1
    full = (1 << size) - 1
    rows = [full] * size
    for q in PRIMES:
        if q > 127:
            break
        step = pow(2, K + e, q)
        n = 1 + h * pow(2, EXPONENT, q)
        squares = [(1 + (i - bound) * step)**2 % q for i in range(q)]
        repeat = ((1 << (((size + q - 1) // q) * q)) - 1) // ((1 << q) - 1)
        allowed = []
        for s in squares:
            mask = sum(1 << j for j, t in enumerate(squares) if (n + 1 - s - t) % q in SQUARES[q])
            allowed.append(mask * repeat & full)
        for i, row in enumerate(rows):
            if row:
                rows[i] = row & allowed[i % q]
    hits = []
    for i, row in enumerate(rows):
        while row:
            j = (row & -row).bit_length() - 1
            hits.append((i - bound, j - bound))
            row &= row - 1
    assert size == 15_597 and hits == [(-7168, 3072), (3072, -7168)]
    for a, b in hits:
        assert a * a + b * b == 2 * h << 20 and -2 * (a + b) == 1 << 13
        assert K + e + 13 == 2 * 83_048_203
    q = 13_037
    assert fmpz(q).is_prime() and q % 8 == 5
    assert (1 + h * pow(2, 2 * K, q)) % q == 0
    print("Ordered root pairs and surviving signed indices", size**2, hits)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert EXPONENT == 2 * K + 1 == 332_192_807 and COUNT == 1 << 26
    tiny()
    progression()
    first_center()
    both_roots()
    print("CPU seconds", round(process_time() - start, 4))
