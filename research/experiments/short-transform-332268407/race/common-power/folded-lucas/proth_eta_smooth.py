"""Replay a bounded smooth-order screen and its local quotient checks."""

from collections import Counter
from hashlib import sha256
from math import gcd, lcm
from struct import pack

from flint import fmpz

from proth_eta import EXPONENT
from proth_eta_band import UPPER, selected
from proth_eta_erasure import LIMIT, TARGETS, current_mask


E = lcm(*range(1, 48))
ORDER = 2*EXPONENT*E
STOP = 1 << 40
RECORD_SHA = "c741c701ebafb139ea5cb48d613f764d6b186e301a6d0927d7a5c48cbd4fa563"
MASK_SHA = "f4633350133571c6e394c4d4d1f78388720d625c0b95856e1970dea2019943db"


def prime_orders():
    """Generate the even divisors d in range for which d+1 is prime."""
    orders = [2]
    for p, exponent in fmpz(ORDER//2).factor():
        powers = [int(p)**j for j in range(int(exponent)+1)]
        orders = [d*u for d in orders for u in powers if d*u < STOP]
    orders = sorted(d for d in orders if d > UPPER)
    assert len(orders) == 178_187
    for d in orders:
        if gcd(d+1, E) == 1 and fmpz(d+1).is_prime():
            yield d


def quotients(h, q):
    """Compute the two local power quotients and the cofactor, each modulo q."""
    modulus = q*q
    f, first = divmod(pow(2, EXPONENT*E, modulus)-1, q)
    g, second = divmod(pow(-h, E, modulus)-1, q)
    c, remainder = divmod((1+h*pow(2, EXPONENT, modulus)) % modulus, q)
    assert first == second == remainder == 0
    assert f and g and c and (f+g+E*c) % q == 0
    return f, g, c


def smooth_records(mask):
    """Yield (label, prime, f, g, cofactor residue) in increasing prime order."""
    count = 0
    for d in prime_orders():
        q = d+1
        count += 1
        assert ORDER % d == 0 and pow(2, EXPONENT*E, q) == 1
        h = q-pow(2, d-EXPONENT, q)
        t, rem = divmod(h, 3)
        if rem == 2 and selected(mask, t):
            assert h == (-pow(2, -EXPONENT, q)) % q
            yield t, q, *quotients(h, q)
    assert count == 28_612


def smooth_mask():
    mask = current_mask()
    rows = list(smooth_records(mask))
    assert len(rows) == len({t for t, *_ in rows}) == 24
    assert all(t < LIMIT for t, *_ in rows)
    groups = Counter((E % (q-1) == 0, EXPONENT*E % (q-1) == 0)
                     for _, q, *_ in rows)
    assert groups == {(True, True): 16, (False, True): 2, (False, False): 6}
    assert sha256(b"".join(pack("<IQQQQ", *row) for row in rows)).hexdigest() == RECORD_SHA
    for t, *_ in rows:
        mask[t//8] &= ~(1 << (t % 8))
    bits = int.from_bytes(mask, "little")
    assert bits.bit_count() == 5_429_716
    assert (bits & ((1 << LIMIT)-1)).bit_count() == TARGETS-24
    assert sha256(mask).hexdigest() == MASK_SHA
    return mask


def check_dyadic():
    """Compare the stabilized 64-bit formula with small direct powers."""
    factor = (pow(3, 1 << 63, 1 << 129)-1) >> 65
    assert factor == 12_299_856_942_547_122_749
    for m in (64, 65, 127):
        for h in (2, 5, 2+3*((1 << 26)-1)):
            n = 1+(h << m)
            numerator = pow(3, n-1, 1 << (m+66))-1
            quotient = (numerator >> (m+2))*pow(n, -1, 1 << 64)
            assert (quotient-h*factor) % (1 << 64) == 0


if __name__ == "__main__":
    check_dyadic()
    smooth_mask()
    print("Smooth-order exclusions", 24, "remaining", 5_429_716, "target prefix", TARGETS-24)
    print("Mask SHA256", MASK_SHA)
