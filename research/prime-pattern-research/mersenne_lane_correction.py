"""Checked folded M19 transforms and native carry arithmetic for the 10M plan."""

from math import gcd
from random import Random
from typing import NamedTuple

from mersenne_folded_correction import EXPONENT, N, P, Q, envelope, lift
from mersenne_radix_five import P31, P61, coefficients, direct, origins, root, value, weighted_product

SLACK = 1 << 25
FOLDS = (8, 4, 2)


def peak(n, p, phase):
    """Exact coefficient peak when every input magnitude may grow by SLACK."""
    width, r = divmod(p, n)
    half = 1 << (width-1)
    total = 2*n-1-phase
    big = r + max(0, r-phase-1)
    return envelope(n, p, phase) + 2*SLACK*half*(total+big) + SLACK**2*total


def fits(n, p, fold, parity):
    """Sufficient coefficient bound including the high digit left by carryFinal."""
    unit = (2 if parity else 1)*Q
    short_bits, extra = divmod(19, fold)
    limit = 1 << (short_bits-1)
    wide = peak(n, p, 0)
    narrow = peak(n, p, extra*(n//fold))
    return wide < (2*limit-1)*unit and narrow < limit*unit


def cutoff(n, fold, parity, widths):
    """Search each width interval separately to check the digit-size transitions."""
    last = 0
    for width in widths:
        lo, hi = width*n-1, (width+1)*n
        while hi-lo > 1:
            mid = (lo+hi)//2
            if fits(n, mid, fold, parity):
                lo = mid
            else:
                hi = mid
        if lo >= width*n:
            assert last in (0, width*n-1) and fits(n, width*n, fold, parity)
            last = lo
    return last


def layout(fold):
    """Indexed by increasing phase. Long slots take the lowest phases."""
    if fold not in FOLDS:
        raise ValueError("unsupported folding factor")
    bits, extra = divmod(19, fold)
    positions = [(j*pow(fold, -1, 19) % 19, 1 << (bits-1+(j < extra))) for j in range(fold)]
    assert sum((2*b-1) << z for z, b in positions) == P
    return positions


def decode(residue, slots):
    packed = (residue + sum(b << z for z, b in slots)) % P
    if packed == 0:
        raise ArithmeticError("zero and all ones alias")
    return [((packed >> z) & (2*b-1))-b for z, b in slots]


class Split(NamedTuple):
    t: int
    n31: int
    h: int

    def integer(self):
        """Exact reference for checking the carry path, which uses separate parts."""
        return self.t*P31+self.n31+self.h*Q


def unsigned_crt(c, alternate_zero=False):
    """Convert the primary residues to [0,Q) including M31's alternate zero."""
    n31 = c % P31
    if alternate_zero and n31 == 0:
        n31 = P31
    t = (c % P61 - n31)*((1 << 31)+1) % P61
    if t > P61//2:
        t -= P61
    return Split(t, n31, int(t*P31+n31 < 0))


def recover(x, y, p, fold, parity):
    """Reconstruct the raw integer coefficients using only the three packed transforms."""
    n = len(x)
    slots = layout(fold)
    m = n//fold
    length = m//10
    if (length < 2 or (P+1) % length or n % (10*fold) or p < 35*n
            or len(y) != n or gcd(p, n) != 1 or gcd(19, n) != 1
            or (parity and x is not y) or not fits(n, p, fold, parity)):
        raise ValueError("incompatible input or insufficient correction range")
    e = origins(n, p)
    for row in (x, y):
        if any(abs(a) > (1 << (e[k+1]-e[k]-1))+SLACK for k, a in enumerate(row)):
            raise ValueError("input outside the proved envelope")
    phase = [-p*k % n for k in range(n)]
    inverse = pow(n, -1, 19)
    shifts = [f*inverse % 19 for f in phase]

    def pack(row):
        out = [0]*m
        for k, a in enumerate(row):
            out[k % m] += a << shifts[k]
        return [a % P for a in out]

    parts = [unsigned_crt(a, True) for a in coefficients(x, y, p)]
    if parity:
        for k, (t, n31, h) in enumerate(parts):
            bit = lift(x, p, k, 0) & 1
            h += (t+n31+h+bit) & 1
            parts[k] = Split(t, n31, h)
    left = pack(x)
    right = left if x is y else pack(y)
    result = weighted_product(left, right, 19)
    # M31 = 4095 and Q = 61425 in M19. Reduce t before multiplying to stay in i64.
    known = pack([((t % P)*4095+n31+h*61425) % P for t, n31, h in parts])
    unit = 2*Q if parity else Q
    inv_unit = pow(unit, -1, P)
    for i, r in enumerate(result):
        unweight = -(phase[i] % m)*inverse % 19
        d = decode(((r-known[i])*inv_unit << unweight) % P, slots)
        for k in range(i, n, m):
            t, n31, h = parts[k]
            parts[k] = Split(t, n31, h+(1+parity)*d[phase[k]//m])
    return parts


def carry_step(parts, incoming, bits, scale, *, sloppy_width=None):
    """Emulate PRPLL's signed CRT lift and correct its carry without forming i128."""
    t, n31, h = parts
    low = scale*((t-h)*P31+n31)+incoming
    assert -(1 << 95) <= low < 1 << 95
    if sloppy_width is not None:
        word = low % (1 << sloppy_width)
    else:
        midpoint = 1 << (bits-1)
        word = (low+midpoint) % (2*midpoint)-midpoint
    correction = scale*h*((1 << (92-bits))-(1 << (61-bits)))
    outgoing = ((low-word) >> bits)+correction
    assert abs(correction) < 1 << 63 and abs(outgoing) < 1 << 63
    assert scale*parts.integer()+incoming == word+(outgoing << bits)
    return word, outgoing


def carry_pairs(raw, e, scale):
    """First pass emits independent pair carries. The second adds the neighbor's carry."""
    width = e[-1]//len(raw)
    digits = []
    carries = []
    for k in range(0, len(raw), 2):
        first, mid = carry_step(raw[k], 0, e[k+1]-e[k], scale, sloppy_width=width+1)
        second, out = carry_step(raw[k+1], mid, e[k+2]-e[k+1], scale)
        assert max(abs(mid), abs(out)) < (SLACK-4) << width
        digits.extend((first, second))
        carries.append(out)
    for i, k in enumerate(range(0, len(raw), 2)):
        size = 1 << (e[k+1]-e[k])
        extra, low = divmod(digits[k]+carries[i-1]+size//2, size)
        assert abs(extra) <= SLACK
        digits[k] = low-size//2
        digits[k+1] += extra
    return digits


def controls():
    rng = Random(EXPONENT)
    checked = outside = wide = bad_signs = 0
    for n in (160, 320):
        for fold in FOLDS:
            for parity in (False, True):
                p = cutoff(n, fold, parity, range(40, 49))
                while gcd(p, n) != 1:
                    p -= 1
                e = origins(n, p)
                half = [1 << (e[i+1]-e[i]-1) for i in range(n)]
                corner = [-h-SLACK for h in half]
                mixed = [rng.choice((-h-SLACK, h+SLACK)) for h in half]
                zeros = [0]*n
                cases = [(corner, corner), (mixed, mixed), (zeros, zeros)]
                if not parity:
                    cases.extend(((corner, mixed), (mixed, corner)))
                for x, y in cases:
                    parts = recover(x, y, p, fold, parity)
                    raw = direct(x, y, e)
                    assert [v.integer() for v in parts] == raw
                    if x is corner and y is corner:
                        assert raw == [peak(n, p, -p*k % n) for k in range(n)]
                    for scale in (1, 3):
                        actual = value(carry_pairs(parts, e, scale), e)
                        assert actual == scale*value(x, e)*value(y, e) % ((1 << p)-1)
                    checked += n
                    outside += sum(2*abs(c) > Q for c in raw)
                    wide += sum(abs(c) >= 1 << 95 for c in raw)
                # Deliberately omit the conjugate swap or the inverse swap in M19.
                a = [rng.randrange(P) for _ in range(n//fold)]
                reference = weighted_product(a, a, 19)
                for key in ("swap", "inverse_swap"):
                    bad_signs += weighted_product(a, a, 19, **{key: False}) != reference
    assert wide > 0 and bad_signs == 24
    print("coefficient matches, outside Q/2, outside i96, broken swaps", checked, outside, wide, bad_signs)


def counterexamples():
    """A nonzero packed word can decode incorrectly past the coefficient limit."""
    for fold, parity, p in ((8, False, 372_113_449), (8, True, 377_356_313),
                            (4, False, 384_565_253), (4, True, 389_808_131)):
        assert not fits(N, p, fold, parity)
        slots = layout(fold)
        digits = [envelope(N, p, j*N//fold)//((1+parity)*Q) for j in range(fold)]
        residue = sum(d << z for d, (z, _) in zip(digits, slots, strict=True)) % P
        wrong = decode(residue, slots)
        assert wrong != digits
        print("out of range", p, digits, "decoded", wrong)


def target():
    for fold in FOLDS:
        r = root(P, N//(10*fold))
        print("fold, root, product and parity-square ceilings", fold, r,
              *(cutoff(N, fold, a, range(35, 39)) for a in (False, True)))
    assert fits(N, EXPONENT, 4, True) and not fits(N, EXPONENT, 4, False)
    assert fits(N, 39*N-1, 2, False)
    # Probe thresholds between carry words, both representations of zero, and extremes.
    count = 0
    for width in range(35, 39):
        for bits in (width, width+1):
            max_c = N * (1 << (width+bits)) * 1005 // 1000
            for c in (0, P31, -P31, Q, -Q, max_c, -max_c, 1 << (bits-1), -(1 << (bits-1))):
                for delta in (-1, 0, 1):
                    for incoming in (0, (SLACK-5) << width, -((SLACK-5) << width)):
                        for sloppy in (None, width+1):
                            t, a, h = unsigned_crt(c+delta, True)
                            parts = Split(t, a, h+(c+delta)//Q)
                            assert parts.integer() == c+delta
                            for scale in (1, 3):
                                carry_step(parts, incoming, bits, scale, sloppy_width=sloppy)
                                count += 1
    print("signed carry probes", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    target()
    counterexamples()
    controls()
