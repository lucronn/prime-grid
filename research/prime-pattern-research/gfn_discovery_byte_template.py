"""Test periodic low-byte recodings of the real 24-step binary prefix."""

from itertools import product
from math import comb, isqrt
from random import Random

import numpy as np
from gmpy2 import mpz

from gfn_discovery_parity_grid import LOW, N, T
from gfn_discovery_parity_schedule import WARM, exponent_head, plan
from gfn_discovery_plane_witness import digits
from gfn_discovery_sparse_trigger import VISITS, energy_bits
from gfn_dither import shift, square, value


BUDGET = VISITS//4
MENU_BITS = 65536
PERIODS = (*range(1, 257), 512, 1024, 2048, 4096)
LARGE = 32


def pair_limit(lanes):
    t = (isqrt(1+8*BUDGET*lanes)-1)//2
    assert t*(t+1) <= 2*BUDGET*lanes < (t+1)*(t+2)
    return t


def controls():
    radix = 12
    y = [3, 7, 6, 5, 4, 8, 9, 5]
    windows = bad_sign = too_short = passing = 0
    for h in product((-1, 0, 1), repeat=len(y)):
        x = [a-radix*b+c for a, b, c in zip(y, h, shift(h), strict=True)]
        assert value(x, radix) == value(y, radix)
        if max(map(abs, x)) <= radix:
            assert set(h) <= {0, 1}
            passing += 1
        for i in range(1, len(y)-3):
            terms = [(x[i+j]-y[i+j])*radix**j for j in range(4)]
            assert (sum(terms)-h[i-1]) % 256 == 0
            bad_sign += (sum(terms)+h[i-1]) % 256 != 0
            too_short += (sum(terms[:3])-h[i-1]) % 256 != 0
            windows += 1
    assert bad_sign and too_short and passing
    print("Carry windows, wrong sign, short window, bounded inputs",
          windows, bad_sign, too_short, passing)


def tag_checks():
    rng = Random(2026122313)
    rows = bad_wrap = bad_mixed = bad_diagonal = 0
    for n in (8, 32, 64):
        for count in (0, 1, 3, n):
            t = [i*i+3*i+5 for i in range(n)]
            e = [0]*n
            for index in rng.sample(range(n), count):
                e[index] = rng.randrange(1, 16)
            u = [rng.randrange(-32, 33) for _ in range(n)]
            x = [a+b+16*c for a, b, c in zip(t, e, u, strict=True)]
            exact = square(x)
            base = square(t)
            correction = square(e)
            for i in range(n):
                diagonal = 0
                if i % 2 == 0:
                    diagonal = 256*((u[i//2] ^ u[i//2+n//2]) & 1)
                mixed = cyclic = 0
                for j in range(n):
                    k = (i-j) % n
                    term = 2*t[j]*(e[k]+16*u[k])+32*e[j]*u[k]
                    mixed += term if j <= i else -term
                    cyclic += term
                tag = base[i]+mixed+correction[i]+diagonal
                assert (tag-exact[i]) % 512 == 0
                bad_wrap += (mixed-cyclic) % 512 != 0
                bad_mixed += mixed % 512 != 0
                bad_diagonal += diagonal != 0
                rows += 1
    assert bad_wrap and bad_mixed and bad_diagonal
    print("Tags, cyclic mixed, absent mixed, absent high diagonal",
          rows, bad_wrap, bad_mixed, bad_diagonal)


def prefix_bytes(p):
    """Stream the ordinary low digits of floor(3^E/d), under 2^18 positions."""
    assert p.d == 484 and p.radix % 256 == 228
    bits = exponent_head(p)
    exponent = int(bits[:25], 2)
    assert exponent == 0x15E064A8 >> (WARM-24)
    raw, remainder = divmod(mpz(3)**exponent, p.d)
    depth = 18
    powers = [mpz(p.radix)]
    while len(powers) < depth:
        powers.append(powers[-1]**2)

    check = (1 << 61)-1
    reduced = 0
    weight = 1
    result = []
    for i, word in enumerate(digits(raw, powers, depth)):
        if word:
            assert i == len(result) and 3 <= word <= p.radix-3
            result.append(word % 256)
        reduced = (reduced+word*weight) % check
        weight = weight*p.radix % check
    assert len(result) < 2**depth
    assert (p.d*reduced+remainder) % check == pow(3, exponent, check)
    print("Exponent, low digits, remainder, quotient check", exponent,
          len(result), remainder, reduced)
    return np.array(result, dtype=np.int32)


def histogram(words, m, period):
    slots = np.arange(len(words), dtype=np.int32) % period
    return np.bincount(slots*m+words, minlength=period*m).reshape(period, m)


def bounded_hits(words, radix, period):
    """Only h_i and h_(i-1) in {0,1} can reach these interior digits."""
    counts = histogram(words % 16, 16, period)
    offsets = (0, 1, -radix % 16, (1-radix) % 16)
    assert len(set(offsets)) == 4
    possible = sum(np.roll(counts, delta, axis=1) for delta in offsets)
    return int(possible.max(axis=1).sum())


def small_carry_hits(windows, period):
    """Best circular interval of 2 LARGE - 1 residues per phase."""
    counts = histogram(windows, 256, period)
    size = 2*LARGE-1
    cyclic = np.concatenate((counts, counts[:, :size]), axis=1)
    prefix = np.cumsum(cyclic, axis=1, dtype=np.int32)
    possible = prefix[:, size:]-prefix[:, :-size]
    return int(possible.max(axis=1).sum())


def histogram_checks(radix):
    words = np.array([0, 13, 255, 1, 31, 32, 17, 254, 229, 227], dtype=np.int32)
    offsets = {0, 1, -radix % 16, (1-radix) % 16}
    for period in (1, 2, 3, 5):
        bounded = small = 0
        for phase in range(period):
            block = words[phase::period].tolist()
            bounded += max(sum((u-y) % 16 in offsets for y in block) for u in range(16))
            small += max(sum(abs((u-y+128) % 256-128) < LARGE for y in block)
                         for u in range(256))
        assert bounded == bounded_hits(words, radix, period)
        assert small == small_carry_hits(words, period)


def periodic(p):
    c = p.radix
    words = prefix_bytes(p)
    length = len(words)
    assert pow(c, 4, 256) == 0
    windows = sum(pow(c, j, 256)*words[1+j:length-3+j] for j in range(4)) % 256
    assert len(windows) == length-4
    # Use the whole ST radius instead of 0.995 ST to favor recoding.
    energy = isqrt(N*(p.s*p.t)**2)
    height = (isqrt(energy)+c)//(c-1)
    large = energy//((LARGE-1)*c-height)**2
    print("Carry ceiling, large carries at most", height, large)
    nibble, byte = [], []
    for period in PERIODS:
        nibble.append((length-1-bounded_hits(words[1:], c, period), period))
        missed = len(windows)-small_carry_hits(windows, period)-large
        byte.append(((missed+3)//4, period))
        if period in (1, 16, 256, 512, 1024, 2048, 4096):
            print("Period ceiling, minimum nibble and byte exceptions with period",
                  period, min(nibble), min(byte))
    for group in (nibble, byte):
        t, _ = min(group)
        assert t > pair_limit(128)
        visits = (t*(t+1)+255)//256
        print("Minimum list, packed visits, budget multiple", t, visits, visits/BUDGET)


def coverage(p):
    # Uniform residue, a bound on the Euclidean ball for any guarded digits.
    assert T < 7901*458*LOW and N == 2**21 and 1449**2 > N
    assert (3384*LOW-128*1449)**2 > 1449*7901*LOW**2
    assert 2*22*68*3384**2 < 7*25*94*N
    ball = (94**1024).bit_length()*(N//2048)
    assert N*256 < LOW
    assert sum(256**m for m in PERIODS) <= 2**MENU_BITS
    # Period 4096 for every integer-valued polynomial of degree at most 31.
    assert all(comb(4096, j) % 256 == 0 for j in range(1, 32))
    bits = energy_bits(p)
    print("Guarded ball extra bits", ball)
    for lanes in (32, 128):
        t = pair_limit(lanes)
        choose = (comb(N, t)-1).bit_length()
        redraw = bits-MENU_BITS-choose-t
        assert redraw > 0
        print("Lanes, maximum list, positions bits, timed redraw saving in bits",
              lanes, t, choose, redraw)
        for width in (4, 8):
            constrained = width*(N-t)-MENU_BITS-choose
            assert constrained > ball > N+1
            print("Bit width, uniform residue savings for digit and square guards",
                  width, constrained-N-1, constrained-ball)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    candidate = plan()
    controls()
    tag_checks()
    histogram_checks(candidate.radix)
    coverage(candidate)
    periodic(candidate)
