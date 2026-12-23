"""One reflected quadratic block, with a derivative readout for singleton hits."""

from hashlib import sha256
from math import gcd, prod
from sys import argv
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx


M = 332_192_807
FIRST = 3073
SIZE = 1 << 26
WIDTH = 1 << 13
N = 12_824_674
MASK_HASH = "abcab8e8ac545fd7501e071a51f7f5a1e5ae8ab9f5fd3944c50e188a4ec78fee"
MISSES = (3, 5, 7, 11, 13, 17, 19, 23, 29)
HITS = {
    11_553_007: 536_871_463,
    35_565_077: 536_872_519,
    33_001_735: 536_872_639,
    32_593_939: 536_873_611,
}


def reflected_block(c, width, modulus):
    """Polynomial in the squared center, and its formal derivative in c."""
    ring = fmpz_mod_poly_ctx(modulus)
    level = []
    for t in range(3, 3*width, 6):
        a = c*t*t
        value = ring([(1+a)**2, 2*c*(1-a), c*c])
        derivative = ring([2*t*t*(1+a), 2-4*a, 2*c])
        level.append((value, derivative))
    while len(level) > 1:
        level = [(u*v, du*v+u*dv) for (u, du), (v, dv) in zip(level[::2], level[1::2])]
    return level[0]


def product_and_hits(modulus, count, width, exponent=M):
    """No factorization of modulus is supplied."""
    assert width >= 2 and width & (width-1) == 0 and count % width == 0
    c = 29*pow(2, exponent, modulus) % modulus
    block, parameter = reflected_block(c, width, modulus)
    centers = [FIRST+6*i+3*(width-1) for i in range(0, count, width)]
    values = block.multipoint_evaluate([x*x for x in centers])
    result = 1
    marked = []
    for j, value in enumerate(values):
        result = result*int(value) % modulus
        common = gcd(int(value), modulus)
        if common != 1:
            marked.append((j, common))
    hits = {}
    fallback = 0
    if marked:
        points = [centers[j]**2 for j, _ in marked]
        dy = block.derivative().multipoint_evaluate(points)
        dc = parameter.multipoint_evaluate(points)
        for (j, g), u, v in zip(marked, dy, dc, strict=True):
            lower = j*width
            den = 6*centers[j]*int(u) % g
            if gcd(den, g) == 1:
                offset = (c*int(v)-(FIRST+6*lower)*centers[j]*int(u))
                index = lower+offset*pow(den, -1, g) % g
                if index < lower+width and (1+c*(FIRST+6*index)**2) % g == 0:
                    hits[index] = g
                    continue
            fallback += 1
            for index in range(lower, lower+width):
                divisor = gcd(1+c*(FIRST+6*index)**2, g)
                if divisor != 1:
                    hits[index] = divisor
    return result, hits, len(marked), fallback


def controls():
    samples = scanned = 0
    for exponent in (3, 25, M):
        for modulus in (9, 31, 31**2, 31*37*47, 31**3*59**2, 11*31*37*59*61):
            for width in (2, 8, 32, 128):
                count = 512
                result, hits, _, fallback = product_and_hits(modulus, count, width, exponent)
                c = 29*pow(2, exponent, modulus)
                values = [(1+c*(FIRST+6*i)**2) % modulus for i in range(count)]
                expected = {i: gcd(n, modulus) for i, n in enumerate(values)
                            if gcd(n, modulus) > 1}
                assert result == prod(values) % modulus and hits == expected
                samples += 1
                scanned += fallback
    print("Small products, fallback blocks", samples, scanned)


def full():
    modulus = prod(HITS.values())*prod(MISSES)
    start_time = process_time()
    value, hits, marked, fallback = product_and_hits(modulus, SIZE, WIDTH)
    elapsed = process_time()-start_time
    assert hits == HITS and not fallback
    for i, p in HITS.items():
        assert fmpz(p).is_prime() and p > 6*SIZE+3064
        assert (1+29*pow(2, M, p)*(FIRST+6*i)**2) % p == value % p == 0
    for p in MISSES:
        assert fmpz(p).is_prime()
        c = 58*pow(4, (M-1)//2, p)
        cycle = [(1+c*(FIRST+6*i)**2) % p for i in range(p)]
        whole, tail = divmod(SIZE, p)
        assert prod(cycle) % p != 0
        assert pow(prod(cycle), whole, p)*prod(cycle[:tail]) % p == value % p
    print("Full interval modulus, bits, residue", modulus, modulus.bit_length(), value)
    print("Hits, marked, fallback", hits, marked, fallback)
    print("Product and lookup CPU", elapsed)


def extend(live):
    from proth_cm58wrapwalk import MASK_HASH as prior_hash, N as prior_n

    assert sha256(live).hexdigest() == prior_hash
    fresh = {i: p for i, p in HITS.items() if live[i]}
    for i, p in fresh.items():
        assert fmpz(p).is_prime() and p > SIZE
        assert (1+29*(FIRST+6*i)**2*pow(2, M, p)) % p == 0
        live[i] = 0
    remaining = live.count(1)
    digest = sha256(live).hexdigest()
    assert remaining == prior_n-len(fresh) == N and digest == MASK_HASH
    print("Fresh exclusions", fresh)
    print("Remaining, excluded, hash", remaining, SIZE-remaining, digest)
    return live


def mask():
    from proth_cm58wrapwalk import mask as prior

    return extend(prior())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    full()
    if "--mask" in argv:
        mask()
    print("CPU seconds", process_time()-start)
