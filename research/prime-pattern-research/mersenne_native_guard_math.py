"""Exact checks for the two weighted evaluations of a 10M cyclic product."""

from math import gcd, isqrt

from mersenne_radix_five import MODULUS, P31, P61, SIZE, conditional_log10

SMALL = 8191
WIDE = 2**32 - 17
ROOT = 2_749_435_716
P = 408_944_629
LIMIT = 15 << 56


def single_field_bound():
    # For a prime field of order q > 2H, the 2H nonzero signed multiples
    # of each nonzero weight are distinct. A collision between different
    # positions cancels two displacements. Thus q-1 >= 2HN is necessary
    # to cover every abstract pair with amplitudes up to H.
    for p, expected in ((P, 330), (409_909_920, 660)):
        term = (1 << (2*p//SIZE)) * 65**2 // 64**2
        h = (SIZE*term + MODULUS//2 + P31) // MODULUS
        field_floor = 2*h*SIZE + 1
        assert h == expected and field_floor > 2**32
        print("p", p, "layout bound", h, "single prime-field order at least", field_floor)


def paired_errors():
    """Fold two CRT errors into one checksum slot, using every possible gap."""
    # F_j = (-p*j) mod N permutes the N integers 0 .. N-1 for gcd(p,N)=1.
    # After cancellation of the smaller F weight, the errors are b*z^d - a.
    assert all(WIDE % i for i in range(2, isqrt(WIDE)+1))
    assert all(SMALL % i for i in range(2, isqrt(SMALL)+1))
    assert gcd(SMALL*WIDE, MODULUS) == 1
    assert pow(ROOT, SIZE, WIDE) == 2 and pow(4096, SIZE, SMALL) == 2
    # The small check fixes a modulo 8191 for every b and d mod 13.
    # Enumerate through 1281 as a negative control beyond the proved bound.
    options = []
    for phase in range(13):
        table = {}
        for b in range(1, 1282):
            a = b * pow(4096, phase, SMALL) % SMALL
            if a > SMALL // 2:
                a -= SMALL
            if abs(a) <= 1281:
                ratio = a * pow(b, -1, WIDE) % WIDE
                table.setdefault(ratio, (a, b))
        options.append(table)
    power = 1
    collisions = []
    for gap in range(1, SIZE):
        power = power * ROOT % WIDE
        match = options[gap % 13].get(power)
        if match is not None:
            a, b = match
            assert (b*pow(ROOT, gap, WIDE)-a) % WIDE == 0
            assert (b*pow(4096, gap, SMALL)-a) % SMALL == 0
            collisions.append((gap, a, b))
    assert collisions == [(2153693, -1199, 437), (3239099, -877, 1209), (8332067, -874, 1199)]
    first = min(max(abs(a), b) for _, a, b in collisions)
    # If at each width w the digit has magnitude <= (65/64) 2^(w-1),
    # the width/shift identity gives at most four times 2^76 per term
    # before slack because floor(2p/N) <= 78 throughout the test range.
    assert 2*409_909_920//SIZE == 78
    bound = SIZE * (4 << 76) * 65**2 // 64**2
    max_multiple = (bound + MODULUS//2 + P31) // MODULUS
    assert max_multiple < first
    print("gaps", SIZE-1, "small-check tables", [len(t) for t in options])
    print("first collisions", collisions, "minimum max magnitude", first, "layout bound", max_multiple)


def sign_square(signs):
    square = [0]*(2*len(signs))
    for i, x in enumerate(signs):
        for j, y in enumerate(signs):
            square[i+j] += x*y
    return square


def band_square(n, seed):
    half = []
    for _ in range(n//2):
        seed = (1664525*seed + 1013904223) % 2**32
        half.append(-1 if seed >> 31 else 1)
    square = sign_square(half + half[::-1])
    assert square[n-1] == n and square[-1] == 0
    return square


def even_displacements():
    """A square whose two incorrect CRT lifts also preserve every parity bit."""
    # A(t) = C_256(t) C_512(t^256) has 2^17 unit signs.
    first, second = band_square(256, 3), band_square(512, 1)
    for n, square, expected in ((256, first, 56), (512, second, 96)):
        assert max(abs(square[i])+abs(square[i+n]) for i in range(n-1)) == expected
    length = 256*512
    scale = 229 << 30
    assert scale < 1 << 38 and scale % 2 == 0
    # Enumerate every term of A^2 by splitting the index at radix 256.
    side = 0
    for index in range(2*length-1):
        j, i = divmod(index, 256)
        term = first[i]*second[j] + first[i+256]*(second[j-1] if j else 0)
        if index == length-1:
            assert term == length
        else:
            side = max(side, abs(term))
    assert side == 26_692

    # x(t) = a A(t) (-1 + t^k/2). Only the two full peaks can wrap.
    peak = length*scale**2
    safe = (LIMIT-1)*P31
    assert max(side*scale**2, peak//4) < safe < MODULUS//2-P31
    for coefficient, delta in ((peak, -2*MODULUS), (-peak, 2*MODULUS), (peak//4, 0)):
        n31 = coefficient % P31
        n61 = ((coefficient-n31)//P31) % P61
        if n61 > P61//2:
            n61 -= P61
        returned = n31 + n61*P31
        assert n31 and abs(n61) < LIMIT and abs(returned) < safe
        assert returned-coefficient == delta and returned % 2 == coefficient % 2

    print("even displacement side maximum", side, "peak/Q", peak/MODULUS)
    for k, expected in ((262145, 737170867), (262158, 2819948639)):
        # Three disjoint copies lie entirely where e_j = 39j, so every
        # ordered product has shift zero. The two errors give a nonzero
        # integer displacement 2Q (2^(39*upper) - 2^(39*lower)) below M_p.
        assert P == 39*SIZE-11 and k > 2*length-2 and 11*(2*k+2*length-1) < SIZE
        lower, upper = length-1, length-1+k
        assert 39*upper + (2*MODULUS).bit_length() < P
        low, high = (-P*lower) % SIZE, (-P*upper) % SIZE
        assert low == 11*lower and high == 11*upper and low % 13 == high % 13
        assert pow(4096, high, SMALL) == pow(4096, low, SMALL)
        diff = 2*MODULUS*(pow(ROOT, high, WIDE)-pow(ROOT, low, WIDE)) % WIDE
        assert diff == expected
        print("even displacement", k, "phases", low, high, "predicted wide discrepancy", diff)


def adversarial():
    # C(t) is palindromic. A(t) = product C(t^(16^r)), r=0..3.
    signs = [-1 if i in (1, 2, 13, 14) else 1 for i in range(16)]
    square = sign_square(signs)
    assert square[15] == 16 and square[31] == 0
    assert max(abs(square[i])+abs(square[i+16]) for i in range(15)) == 8
    assert P == 39*SIZE-11
    for signed in (False, True):
        length, scale = (16**4, 7 << 35) if signed else (1 << 17, 1 << 37)
        peak = length * scale**2
        neighbor = peak//2 if signed else (length-1)*scale**2
        assert neighbor < MODULUS//2-P31 and MODULUS//2+P31 < peak < MODULUS
        assert (MODULUS-peak > LIMIT*P31) == (not signed)
        if signed:
            assert neighbor < (LIMIT-1)*P31
        for k in (262145, 262158):
            assert k > 2*length-2 and 11*(2*k+2*length-2) < SIZE
            low = 11*(length-1)
            high = low + 11*k
            assert pow(4096, high, SMALL) == pow(4096, low, SMALL)
            diff = MODULUS*(pow(ROOT, high, WIDE) - pow(ROOT, low, WIDE)) % WIDE
            assert diff != 0
            print("flat" if not signed else "signed", k, "predicted wide discrepancy", diff)
    for radius in (LIMIT*P31 - (2**32+2)*P31, MODULUS-LIMIT*P31):
        print("conditional bounds per p squares and p independent products",
              *(10**conditional_log10(SIZE, P, radius, square=s) for s in (True, False)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    adversarial()
    even_displacements()
    single_field_bound()
    paired_errors()
