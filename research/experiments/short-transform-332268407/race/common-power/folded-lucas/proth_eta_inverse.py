"""Project an interval of possible factors onto the actual Proth progression."""

from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt, prod
from time import perf_counter, process_time

from flint import fmpz, fmpz_mod_poly_ctx

from proth_eta import COUNT, EXPONENT, special_multipliers
from proth_eta_band34 import LIVE, UPPER as START, mask34, selected
from proth_shared import root_product


MIDDLE = START+(1 << 17)
END = MIDDLE+(1 << 18)
NEXT = END+512
PAIR = 17_180_188_416
MASK_SHA = "27af87a741d109490ca17c15e292be118fc0a2678bc6d06f89cc7802b983d8db"
WITNESSES = {
    19_256_909: 17_179_977_611,
    24_715_624: 17_180_007_469,
    60_101_531: 17_180_149_871,
    31_152_630: 17_180_188_471,
    33_866_630: 17_180_188_693,
}


def updated_mask():
    """Replay only the five verified exclusions against the prior selection."""
    mask = mask34()
    for label, p in WITNESSES.items():
        assert selected(mask, label) and START < p <= NEXT and fmpz(p).is_prime()
        assert (1+(2+3*label)*pow(2, EXPONENT, p)) % p == 0
        mask[label//8] &= ~(1 << (label%8))
    assert sha256(mask).hexdigest() == MASK_SHA
    return mask


def small_primes(bound):
    available = bytearray([1])*(bound+1)
    for p in range(2, bound+1):
        if available[p]:
            yield p
            if p*p <= bound:
                available[p*p::p] = bytes((bound-p*p)//p+1)


def balanced(terms):
    """Pair products of comparable bit lengths."""
    levels = {}
    for term in terms:
        size = term.bit_length().bit_length()
        while size in levels:
            term *= levels.pop(size)
            size = term.bit_length().bit_length()
        levels[size] = term
    return prod((levels[i] for i in sorted(levels)), start=fmpz(1))


def binomial(lo, hi):
    return fmpz(lo+1).rising(hi-lo)//fmpz.fac_ui(hi-lo)


def prime_product(lo, hi):
    """Return exactly the product of primes in (lo,hi] without listing those primes."""
    if not 4 <= lo < hi <= 2*lo:
        raise ValueError("expected 4 <= lo < hi <= 2*lo")
    size = max(hi-lo, isqrt(hi))
    value = binomial(lo, hi)
    small = fmpz.primorial_ui(size)
    common = value.gcd(small)
    while common > 1:
        value //= common
        common = value.gcd(common)
    # A surviving p <= lo occurs in a composite multiple p*k. Strip it
    # using a smaller interval for any prime factor of k.
    extra = balanced(binomial(lo//q, hi//q) for q in small_primes(hi//(size+1))
                     if lo//q < hi//q)
    return value//value.gcd(extra)


def root(modulus):
    if modulus == 1:
        return fmpz(0)
    if modulus.gcd(6) != 1:
        raise ValueError("the interval modulus must be coprime to 6")
    return ((-2-pow(fmpz(2), -EXPONENT, modulus))*pow(fmpz(3), -1, modulus)) % modulus


def tiled(lo, hi, modulus, z, mask):
    """Recursively restrict the shared root to shorter intervals, then test remainders."""
    if modulus == 1:
        return
    if hi-lo <= 1024:
        r, v = int(z), int(modulus)
        for d in range(lo+1+(lo & 1), hi+1, 2):
            if d%3 == 0 or d%5 == 0 or d%7 == 0:
                continue
            label = r % d
            if label < COUNT and selected(mask, label) and v % d == 0:
                yield label, d
        return
    mid = (lo+hi)//2
    left = binomial(lo, mid).gcd(modulus)
    right = modulus//left
    yield from tiled(lo, mid, left, z % left, mask)
    yield from tiled(mid, hi, right, z % right, mask)


def block_values(z, modulus, bits):
    """All consecutive block products of z-i via polynomial extrapolation and pairing."""
    if bits < 2 or modulus <= 1:
        raise ValueError("a nontrivial interval and modulus are required")
    ring = fmpz_mod_poly_ctx(modulus)
    width = 1 << (bits//2)
    count = (1 << bits)//width
    last = 2*count-1
    factorial = [fmpz(1)]
    for j in range(1, last+1):
        factorial.append(factorial[-1]*j % modulus)
    if factorial[-1].gcd(modulus) != 1:
        raise ValueError("the interpolation grid is too long for this modulus")
    inverse = [pow(factorial[-1], -1, modulus)]
    for j in range(last, 0, -1):
        inverse.append(inverse[-1]*j % modulus)
    inverse.reverse()
    reciprocal = ring([0]+[factorial[j-1]*inverse[j] % modulus for j in range(1, last+1)])
    values = [z % modulus, (z-1) % modulus]
    degree = 1
    while degree < width:
        # Evaluate the current degree-d polynomial on consecutive integers
        # using its d+1 samples and a single convolution with reciprocals.
        stop = 4*degree+2 if 2*degree < width else 2*count
        weights = []
        for i, value in enumerate(values):
            signed = -value if (degree-i) & 1 else value
            weights.append(signed*inverse[degree-i] % modulus*inverse[i] % modulus)
        conv = ring(weights).mul_low(reciprocal.truncate(stop), stop)
        for j in range(degree+1, stop):
            scale = factorial[j]*inverse[j-degree-1] % modulus
            values.append(scale*int(conv[j]) % modulus)
        values = [values[i]*values[i+1] % modulus for i in range(0, stop, 2)]
        degree *= 2
    return values


def direct_blocks(z, modulus, bits):
    """Independent monic product and multipoint remainder tree."""
    width = 1 << (bits//2)
    ring = fmpz_mod_poly_ctx(modulus)
    polynomial = root_product(ring, range(width))
    points = [z-i for i in range(0, 1 << bits, width)]
    return [fmpz(int(a)) for a in polynomial.multipoint_evaluate(points)]


def select_blocks(values, aggregate, z, mask):
    """Read labels without factoring the interval modulus."""
    width = COUNT//len(values)
    remaining = aggregate
    for block, value in enumerate(values):
        if remaining == 1:
            return
        part = value.gcd(remaining)
        if part == 1:
            continue
        remaining //= part
        start = block*width
        label = int(z % part)
        if start <= label < start+width:
            if selected(mask, label):
                yield label, int(part)
            continue
        # Several distinct offsets hit this block. Their prime divisors
        # are larger than the entire list, so no factor can appear twice.
        for t in range(start, start+width):
            divisor = part.gcd(z-t)
            if divisor > 1:
                if selected(mask, t):
                    yield t, int(divisor)
                part //= divisor
                if part == 1:
                    break
        assert part == 1


def phase_window(g, lo, hi):
    """Certified enclosure of sum(1/p) from the aggregate alone."""
    if g == 1:
        return Fraction(), Fraction()
    k, base = 0, 1
    while base*lo < g:
        k += 1
        base *= lo
    if k == 0 or g > hi**k or hi**(k-1) >= base:
        raise ValueError("subdivide to make the factor count unambiguous")
    if k == 1:
        return Fraction(1, g), Fraction(1, g)
    if k == 2 and (hi-lo)**2 < lo:
        exact = Fraction(lo+g//lo, g)
        return exact, exact
    # Floor the geometric mean after scaling, using one exact k-th root.
    scale = 1 << 72
    floor = int(fmpz((k*scale)**k//g).root(k))
    error = Fraction(k*(hi-lo)**2, 8*lo**3)
    return Fraction(floor, scale), Fraction(floor+1, scale)+error


def read_word(g, lo, hi):
    lower, upper = phase_window(g, lo, hi)
    word = round((lower+upper)*(1 << 63))
    if max(abs((1 << 64)*edge-word) for edge in (lower, upper)) >= 1:
        raise ValueError("subdivide to achieve the requested precision")
    return word


def test_small():
    total = 0
    for lo in range(4, 92):
        expected = 1
        for hi in range(lo+1, 2*lo+1):
            if fmpz(hi).is_prime():
                expected *= hi
            assert prime_product(lo, hi) == expected
            total += 1
    checked = 0
    for bits in range(2, 14):
        width = 1 << (bits//2)
        v = fmpz(997*1009)
        z = fmpz(1025)
        values = block_values(z, v, bits)
        assert len(values)*width == 1 << bits
        for i, value in enumerate(values):
            assert value == prod(range(1025-width*(i+1)+1, 1025-width*i+1)) % v
            checked += 1
    print("Prime products and direct block checks", total, checked)


def projection(lo, hi, mask):
    before = process_time()
    v = prime_product(lo, hi)
    z = root(v)
    if v == 1:
        return {}, 0
    t0 = process_time()
    values = block_values(z, v, 26)
    t1 = process_time()
    raw_product = fmpz(1)
    for value in values:
        raw_product = raw_product*value % v
    raw_product = raw_product.gcd(v)
    hits = dict(select_blocks(values, raw_product, z, mask))
    word = read_word(prod(hits.values()), lo, hi)
    after = process_time()
    reference = direct_blocks(z, v, 26)
    assert values == reference
    print("Projection start, width, modulus bits, raw product, hits, phase word",
          lo, hi-lo, v.bit_length(), raw_product, hits, word)
    print("CPU seconds for support/root, interpolation, extraction, alternate tree",
          *(round(t, 5) for t in (t0-before, t1-t0, after-t1, process_time()-after)))
    return hits, word


def independent(mask):
    """Primality, positive powers, and the multiplier relation in a separate scan."""
    expected = {}
    special = special_multipliers()
    start = process_time()
    primes = raw = 0
    for p in range(START+1, NEXT, 2):
        if not fmpz(p).is_prime():
            continue
        primes += 1
        w = pow(2, EXPONENT, p)
        t = (-1-2*w)*pow(3*w, -1, p) % p
        if t < COUNT:
            raw += 1
            r = (1+(2+3*t)*pow(2, EXPONENT, p*p)) % (p*p)
            assert r and r % p == 0 and t not in special
            if selected(mask, t):
                expected[t] = expected.get(t, 1)*p
    print("Reference primes, raw, eligible, CPU seconds", primes, raw,
          len(expected), round(process_time()-start, 5))
    return expected


def replay():
    test_small()
    mask = mask34()
    held_out, held_word = projection(END, NEXT, mask)
    timings = []
    found = {}
    for lo, hi in ((START, MIDDLE), (MIDDLE, END)):
        start = process_time()
        wall = perf_counter()
        v = prime_product(lo, hi)
        z = root(v)
        middle = process_time()
        for label, p in tiled(lo, hi, v, z, mask):
            found[label] = found.get(label, 1)*p
        timings.append((v.bit_length(), round(middle-start, 5), round(process_time()-middle, 5),
                        round(perf_counter()-wall, 5)))
    print("Support bits, construction/power CPU, scan CPU, wall seconds", timings)
    pair, pair_word = projection(PAIR, PAIR+512, mask)
    aggregate = prod(found.values())
    word = read_word(aggregate, START, END)
    print("Main records, aggregate, fractional word", sorted(found.items()), aggregate, word)
    expected = independent(mask)
    assert pair == {t: p for t, p in found.items() if PAIR < p <= PAIR+512}
    assert gcd(aggregate, prod(held_out.values())) == 1
    for hits, estimate in ((held_out, held_word), (pair, pair_word), (found, word)):
        assert all(fmpz(p).is_prime() for p in hits.values())
        exact = sum((Fraction(1, p) for p in hits.values()), Fraction())
        assert abs(exact*(1 << 64)-estimate) < 1
    assert len(found) == 5
    for t in found:
        mask[t//8] &= ~(1 << (t%8))
    for t, p in held_out.items():
        found[t] = found.get(t, 1)*p
        mask[t//8] &= ~(1 << (t%8))
    assert found == expected == WITNESSES
    assert sha256(mask).hexdigest() == MASK_SHA
    remaining = int.from_bytes(mask, "little").bit_count()
    assert remaining == LIVE-len(found)
    print("New cutoff, eligible, SHA-256", NEXT, remaining, sha256(mask).hexdigest())


if __name__ == "__main__":
    replay()
