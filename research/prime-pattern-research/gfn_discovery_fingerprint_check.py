"""Independent cyclic matching checks using exact discarded products."""

from collections import Counter
from random import Random

from flint import fmpz


WORD = 1 << 32
Q = 9_671_406_547_909_834_033_856_513


def fingerprint(x, u, base):
    """Derive the tag by subtracting all missing terms from the full product."""
    x2, low_x = divmod(x, base**2)
    x1, x0 = divmod(low_x, base)
    high_u, low_u = divmod(u, base**2)
    u3, u2 = divmod(high_u, base)
    u1, u0 = divmod(low_u, base)
    discarded = low_x*low_u - (x1*u1//base)*base**3
    discarded += ((x0*u2) % base + (x2*u0) % base)*base**2
    assert 0 <= discarded < 5*base**3
    full, remainder = divmod(x*u-discarded, base**3)
    six = x0*u3+x1*u2+x2*u1 + x0*u2//base+x1*u1//base+x2*u0//base
    assert remainder == 0 and (full-six) % base == 0
    return full % base


def reduced(bits, q):
    """Group all doubled-range inputs by exact residue and count every match."""
    base = 1 << bits
    assert 8*q < base**3
    inverse = pow(q, -1, base**4)
    groups = [Counter() for _ in range(q)]
    for y in range(2*q):
        u = y*inverse % base**4
        for x in range(2*q):
            groups[x*y % q][fingerprint(x, u, base)] += 1
    checked = 0
    for residue, group in enumerate(groups):
        for left, n in group.items():
            for right, m in groups[-residue].items():
                assert (-right-left) % base <= 9
                assert (-right-(left & ~1)) % base <= 10
                checked += n*m
    if fmpz(q).is_prime():
        assert checked == 16*((2*q-1)**2+(q-1)**3)
    print("Word bits, modulus, matching quadruples", bits, q, checked)


def lookup(left, probe):
    """Use the two interval endpoints to select buckets and bitmap positions."""
    bucket, low = divmod(left, 1 << 21)
    suffix = low >> 1
    assert suffix < 1 << 20
    masks = {}
    for endpoint in (probe, (probe-10) % WORD):
        head, slot = divmod(endpoint >> 16, 32)
        masks[head] = masks.get(head, 0) | (1 << slot)
    if not masks.get(bucket, 0) & (1 << (suffix >> 15)):
        return False
    even = (bucket << 21) | (suffix << 1)
    return (probe-even) % WORD <= 10


def physical():
    assert Q < 1 << 83 and Q % (1 << 22) == 1 and fmpz(Q).is_prime()
    inverse = pow(Q, -1, WORD**4)

    def check(x, y, z, w):
        assert (x*y+z*w) % Q == 0 and max(x, y, z, w) < 2*Q
        left = fingerprint(x, y*inverse % WORD**4, WORD)
        probe = -fingerprint(z, w*inverse % WORD**4, WORD) % WORD
        assert (probe-left) % WORD <= 9 and lookup(left, probe)
        return left, probe

    # Both exact and truncated difference limits are attained by this pair.
    x = 5_513_676_456_031_702_047_229_416
    y = 9_070_170_955_155_534_295_512_946
    left, probe = check(x, y, Q-x, y)
    assert (left, probe) == (2_976_832_061, 2_976_832_070)
    assert probe-(left & ~1) == 10
    for divisor, expected in ((1, 2), (2048, 2_097_155), (65536, 65_538)):
        y = WORD**4//divisor % Q
        assert check(1, y, Q-1, y) == (WORD//divisor-1, expected)
    # Against zero the wrap fixture passes the short tag but fails exact equality.
    y = WORD**4 % Q
    assert y != 0 and lookup(fingerprint(1, y*inverse % WORD**4, WORD), 0)
    assert check(0, 0, 0, 0) == (0, 0)
    rng = Random(20261222597)
    for limit in (Q, 2*Q):
        for _ in range(4096):
            x, y = rng.randrange(limit), rng.randrange(limit)
            z = rng.randrange(1, Q)
            w = -x*y*pow(z, -1, Q) % Q
            check(x, y, z+(limit-Q), w+(limit-Q))
    print("Sharp differences 9 and 10, three boundaries, false match, zero and 8192 pairs passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    for bits, q in ((3, 17), (4, 33), (4, 97), (5, 193), (6, 257)):
        reduced(bits, q)
    physical()
