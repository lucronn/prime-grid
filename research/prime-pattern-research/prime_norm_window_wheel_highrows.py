"""High-bit alignment and an exact XOR sweep by compressed quotient row."""

from collections import Counter, defaultdict
from decimal import Decimal as D
from itertools import product
from math import gcd, isqrt
from random import Random

import prime_norm_window_wheel_orderedblocks as ordered


PANELS = 16
LENGTH = 1 << 19
R = 166_096_404
A = 110_730_965
K = 2*R - 19
V_BITS = 173_058_884
P_BITS = 48_402_918


def shaped(wheel, k, a, bits=50):
    d = wheel.bit_length()
    mantissa = wheel >> (d-bits)
    multiplier = (1 << (2*bits)) // (18*(mantissa+1)) - 1
    shift = k-a-d-bits
    return multiplier, shift


def physical():
    assert K-A-V_BITS-P_BITS == 22
    assert K-A-P_BITS-50-(V_BITS-80) == 52
    assert A+P_BITS+5+V_BITS-80+2 == 2*R-114
    assert 18*2**17*2**3 > 2**24
    assert 18*2**17 < 2**22
    assert 38*2**-50 < 2**-44
    assert 9*2**-50 - 2**-95 > 2**-48
    assert 18*2**-24 - LENGTH*2**-44 > 2**-20
    assert (18*3*2**-22 + LENGTH*2**-44)/(1-2**-44) < 2**-16
    assert A+P_BITS+5+19+128*36 < 160_000_000
    assert V_BITS-80-88-1 > R+127
    assert 2*R-A-1-V_BITS-P_BITS == 40
    cap = (V_BITS+P_BITS+1)//2+179965+41
    assert cap == ordered.draw.offset.draw.CAP
    tail = 2**23 * D(24).sqrt() * (-D(2)*179965**2/(V_BITS+3*P_BITS)).exp()
    assert tail < D(2)**-259
    assert 72*(1-2**-44)**-1 < 128
    assert (R//2 + 37) < R-26
    print("proof cap", cap, "tail", f"{tail:.9e}", "log2", f"{tail.ln()/D(2).ln():.3f}")


def scaled_checks():
    # Keep all relative spacings. Only the word lengths change.
    r, a, largest = 207, 95, 78
    k = 2*r-19
    s = k-a-largest-22
    m, x, v = 1 << k, 1 << (2*r), 1 << s
    big, small = v >> 80, v >> 168
    random = Random(20261220)
    checks = Counter()
    for d in (largest-1, largest):
        words = [2**(d-1)+1, 2**d-1]
        words.extend(random.randrange(2**(d-1), 2**d) | 1 for _ in range(30))
        for wheel in words:
            if wheel % 3 == 0:
                wheel += 2 if wheel+2 < 2**d else -2
            assert wheel.bit_length() == d and gcd(wheel, 6) == 1
            base = 18 << a
            c = (-(x+(3 << a))*pow(base, -1, wheel)) % wheel
            multiplier, shift = shaped(wheel, k, a)
            slope = multiplier << shift
            rough_mul, rough_shift = shaped(wheel, k, a, 30)
            rough = rough_mul << rough_shift
            assert shift-s+80 in (52, 53) and multiplier < 2**47
            assert (k-a-d-50) > 0 and slope > 2**(s+17)
            for p in (33554467, 2147483647, 4294967291, 68719476731):
                residue_r = big % p
                addition = ((residue_r << (shift-s+80)) % p)*multiplier % p
                assert addition == slope % p and (residue_r << 80) % p == v % p
                assert (((residue_r << 49) % p) << 48) % p == 2**(s+17) % p
                checks["residue triples"] += 1
            for origin, t in product((2, v+big-1), (2, big+small-1)):
                first = x+1+(3 << a)+base*(c+wheel*(origin+v))
                stride = base*wheel*(slope+1+2*t)
                delta = m-stride
                assert m >> 48 < delta < m >> 44
                assert 0 < first-17-LENGTH*stride < stride >> 16
                old = first-base*wheel*v
                stock_step = base*wheel*(1+2*t)
                wide_step = stock_step+base*wheel*2**(s+17)
                assert (old-17)//stock_step >= 2**114
                assert (old-17)//wide_step < 2**22
                assert old+(LENGTH-1)*wide_step < 157*x//100
                for i in (0, 1, 325198, 325976, LENGTH-1):
                    n = first+i*stride
                    assert n % wheel == 1 and n % 72 == 17 and x < n < 2*x
                    assert n >> k == (n-17)//stride == LENGTH+i
                    assert m >> 20 < n % m < m >> 16
                    assert ((n-1) >> (a+1)) < 1 << (2*r-a)
                    checks["labels"] += 1
                    checks["no bias fails"] += (old+i*stride) >> k != LENGTH+i
                    low_precision = first + i*base*wheel*(rough+1+2*t)
                    checks["30-bit fails"] += low_precision >> k != LENGTH+i
    assert checks["no bias fails"] and checks["30-bit fails"]
    print("scaled", dict(checks))


def direct(n):
    count = 0
    for y in range(1, isqrt(n//2)+1):
        square = n-2*y*y
        count += square > 0 and isqrt(square)**2 == square
    return count


def sweep(f, step, width, stats):
    q0, z = divmod(f, step)
    last = q0+width-1
    top = f+(width-1)*step
    rows = defaultdict(list)
    cols = defaultdict(list)
    j = 0
    while (value := j*(j+1)//2) <= top:
        q, residue = divmod(value, step)
        rows[q].append(residue)
        j += 1
    for y in range(2, isqrt(36*top+4)+1, 2):
        if y % 18 not in (2, 16):
            continue
        u = (y*y-4)//36
        neg_b, key = divmod(z-u, step)
        assert 0 <= -neg_b <= last
        cols[-neg_b].append((key, u % step > z))
    live = Counter()
    parity = missed = union = omit = 0
    for b in range(last, -1, -1):
        for key in rows.get(last-b, ()):
            live[key] += 1
        if b < q0:
            for key in rows.get(q0-b-1, ()):
                assert live[key] > 0
                live[key] -= 1
        stats["outer"] += 1
        stats["empty row"] += not bool(cols.get(b))
        for key, carry in cols.get(b, ()):
            count = live[key]
            parity ^= count & 1
            union ^= bool(count)
            missed ^= (count & 1) if not carry else 0
            stats["carry" if carry else "plain"] += count
            stats["zero"] += (key == 0)*count
            omit ^= (count-rows.get(last-b, []).count(key)) & 1
    stats["drop carry fails"] += parity != missed
    stats["OR fails"] += union != parity
    stats["last fails"] += omit != parity
    return parity


def miniature():
    for start in (0, 4096):
        stats = Counter()
        for first, step in product(range(start, start+17, 4), (1, 2, 7, 15, 36, 97, 315)):
            counts = [direct(17+72*(first+i*step)) for i in range(32)]
            for i, n in ((0, 1), (0, 4), (1, 7), (0, 16), (8, 17), (16, 16), (29, 3), (31, 1)):
                expected = sum(counts[i:i+n]) % 2
                assert sweep(first+i*step, step, n, stats) == expected
                stats["blocks"] += 1
        assert all(stats[name] for name in ("zero", "carry", "plain", "empty row",
                                             "drop carry fails", "OR fails", "last fails"))
        print("start", start, dict(stats))


def prices():
    for masked, h, cap in ((False, 325199, 325199), (True, 325977, 225896)):
        bounds = ordered.bounds(h, 5)
        visits = cap*PANELS if masked else bounds["raw"]
        room = ordered.profile(h, 5, cap, D(1), masked)[-1]
        rows = (LENGTH+h)*bounds["calls"]
        cycles = 52709*65536 if masked else 0
        # One second for global shape preparation, one per panel for applying it.
        for micros in ((0, 1, 2) if masked else (0,)):
            extra = D(17)+D(cycles*micros)/10**6
            net = room-extra
            print("prices", masked, micros, "visits", visits, "rows", rows,
                  "extra", extra, "raw", f"{net/bounds['raw']:.10f}",
                  "live", f"{net/visits:.10f}", "ms/row", f"{1000*net/rows:.9f}",
                  "fraction", f"{extra/ordered.YEAR:.10f}")


if __name__ == "__main__":
    physical()
    scaled_checks()
    miniature()
    prices()
