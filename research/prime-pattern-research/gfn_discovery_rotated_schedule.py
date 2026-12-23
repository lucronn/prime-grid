"""A public fourth-power timing control with a known divisor.

For M = C^N + 1, the binary schedule starts H = 3^((M-1)/(2W)) mod M.
The order certificate in gfn_order_remainders.md would require H^W = -1
and H^(W/w_r) != -1 for every retained power w_r, all modulo M. The
known divisor already excludes the first sign. Only the leading bits
are used for timing. A separate plain branch measures repeated squaring.
"""

from hashlib import sha256
from math import prod

from flint import arb, ctx, fmpz
import gmpy2 as mp

from gfn_discovery_parity_check import N
from gfn_discovery_rotated_carry import RADICES, S
from gfn_discovery_rotated_emit import plan
from gfn_dither_device import initializer
from gfn_doubled_order import component
from gfn_order_remainders import retained
from gfn_shift_four import ENDS


D = ENDS[2]
BASE = 16*D
RADIX = BASE**4
L = 4*N
SHIFT = 8
ODD = BASE >> SHIFT
FACTOR = 4_151_522_099_201
STEPS = 332_643_512
PLAIN = SHIFT*L-1
WARM = 28
BLOCK = 1584
HEAD = 1+WARM+4*BLOCK
DIGEST = "4829927e509a0e99200053b3c498433e01cff793ed8c354ceb43a8cbdaf3f0b7"


def divisor():
    """Use the shift-four order rule, omitting the complete factor 17."""
    assert D == 54_074_008_816 and RADIX == RADICES[2] and L == 1 << 23
    assert BASE == ODD << SHIFT and ODD % 2 and BASE % 3
    primes = (17, 19, 59, 109, 1627)
    assert prod(primes) == ODD and all(fmpz(r).is_prime() for r in primes)
    assert retained(SHIFT, "gates", len(primes)) == 4
    kept = primes[1:]
    w = prod(component(r, 37) for r in kept)
    assert pow(ODD, L, w) == 0
    # With F = 2^(8L), U = 17^L V and V < 2^148, these inequalities
    # give U < F^2 and U^2 < F^4 < M. No larger index bound is needed.
    v = w//prod(kept)
    assert v < 1 << 148 and 5*L+148 < 2*SHIFT*L and 1 << (4*SHIFT) < BASE
    return w


def composite_check():
    """Verify the archived 46-bit screen hit and disprove the Euler sign."""
    q = FACTOR
    assert fmpz(q).is_prime() and q < RADIX
    assert pow(RADIX, N, q) == pow(BASE, L, q) == q-1
    # M is 5 mod 12, so a prime would give the negative sign for 3.
    assert (pow(BASE, L, 12)+1) % 12 == 5
    half = pow(BASE, L, 2*(q-1))//2
    sign = pow(3, half, q)
    assert sign != q-1
    return sign


def exponent() -> str:
    """Enclose 6,365 leading bits of C^N/(2W) by two independent routes."""
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    composite_check()
    w = divisor()
    # Keep [low, high] times a common power of two. Round outwards at
    # each square and add the plain suffix only to the exponent height.
    low = high = ODD
    excess = 0
    for _ in range(23):
        low *= low
        high *= high
        trim = max(0, high.bit_length()-HEAD-256)
        low >>= trim
        high = -(-high >> trim)
        excess = 2*excess+trim
    low, high = low//w, -(-high//w)
    drop = low.bit_length()-HEAD
    assert drop > 0 and low >> drop == high >> drop
    prefix = low >> drop
    assert low.bit_length()-1+excess+PLAIN == STEPS
    assert STEPS-PLAIN == 265_534_649

    # Independently round the full positive power and division in MPFR.
    for mode in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=HEAD+256, round=mode):
            value = mp.mpfr(RADIX)**N/(2*w)
            mantissa, power = value.as_mantissa_exp()
            size = mantissa.bit_length()
            assert size+power-1 == STEPS and int(mantissa) >> (size-HEAD) == prefix
    bits = bin(prefix)[2:]
    assert len(bits) == HEAD and sha256(bits.encode()).hexdigest() == DIGEST
    warm = int(bits[:1+WARM], 2)
    assert warm == 0x11239459 and bits[1:1+WARM].count("1") == 11
    triples = [bits[i:i+BLOCK].count("1") for i in range(1+WARM, HEAD, BLOCK)]
    assert triples == [762, 763, 776, 749]
    with ctx.workprec(192):
        height = N*arb(RADIX).log()
        assert (height/arb(10).log()).floor().unique_fmpz()+1 == 100_135_725
        assert (warm >> 1)*arb(3).log() < height < warm*arb(3).log()
    return bits


def schedule() -> str:
    bits = exponent()
    p = plan(RADIX)
    # A final digit -3S encodes (S/C)*3 since C^N = -1 modulo M.
    assert p.s == S and all(pow(RADIX, N, q) != q-1 for q, *_ in p.fields[:5])
    last = -3*S
    assert abs(last) < RADIX and last & 1
    words = [last*scale % q for q, _, _, scale in p.fields]
    assert words[:5] == [0]*5 and all(words[5:])
    for word, (q, _, _, scale) in zip(words, p.fields, strict=True):
        assert word*pow(scale, -1, q) % q == last % q
    return f"""
constexpr char exponent_bits[] = "{bits}";
constexpr U witness[] = {initializer(words)};
constexpr uint8_t witness_parity = {last & 1};
"""


if __name__ == "__main__":
    header = schedule()
    print("Public D, radix, prime divisor, Euler residue modulo divisor",
          D, RADIX, FACTOR, composite_check())
    print("W, mixed and plain steps", divisor(), STEPS-PLAIN, PLAIN)
    print("Timing prefix bits, SHA256, header bytes", HEAD, DIGEST, len(header))
