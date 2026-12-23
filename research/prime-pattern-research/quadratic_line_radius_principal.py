"""Primitive principal-unit traces and reflected product shells at powers of three."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

from flint import arb, ctx

from primitive import divisors
from quadratic_line_cartier import ideal_points
from quadratic_line_proth_fold import X_BITS
from quadratic_line_radius_code import Decoder
from quadratic_line_radius_orientation import selected
from theta_decode import Field


def logs(q):
    """Index the sign quotient by 4, which has order q/3."""
    result = [-1]*q
    x = 1
    for i in range(q//3):
        assert result[x] == result[-x] == -1
        result[x] = result[-x] = i
        x = 4*x % q
    assert x == 1 and pow(4, q//9, q) == 1+q//3
    return result


def sign3(n):
    assert n % 3
    return 1 if n % 3 == 1 else -1


def weight(n):
    return 1 if n % 8 in (1, 3) else -1


def aliases():
    stats = Counter()
    for b in range(2, 8):
        q = 3**b
        h, d = q//3, q//9
        index = logs(q)
        for n in range(1, q, 8):
            if n % 3 == 0:
                continue
            partner = n+2*h
            assert (index[partner % q]-index[n]) % h == (2*sign3(n)*d) % h
            allowed = [m for m in (n, 2*q-n, partner, 2*q-partner) if m % 8 == 1]
            assert allowed == ([n] if b % 2 else [n, 2*q-n])
            stats["clean" if b % 2 else "even-level aliases"] += 1
    q = 3**7
    index = logs(q//3)
    d = q//27
    by_phase = [index[m % (q//3)] for m in range(1, 2*q, 32)]
    for n in range(1, q, 32):
        if n % 3 == 0:
            continue
        shift = sign3(n)*d-index[n % (q//3)]
        hits = [1+32*j for j, phase in enumerate(by_phase)
                if phase >= 0 and (phase+shift) % (3*d) in (d, 2*d)]
        assert hits == [n]
        stats["shorter level"] += 1
    print("Virtual addresses", dict(stats))


def relative_trace_checks():
    # GF(2^12) contains the order-nine roots. The 2^32 map has two orbits.
    field = Field(12)
    root = field.generator(9)
    for i in range(9):
        point = field.power(root, i)
        relative = 0
        for _ in range(3):
            relative ^= point
            point = field.power(point, 2**32)
        assert point == field.power(root, i)
        assert relative == (point if i % 3 == 0 else 0)
        assert relative ^ field.mul(relative, relative) == int(i in (3, 6))
    print("Order-nine monomial traces", 9)


def rectangle(a, q, stats):
    index = logs(q)
    reduced = logs(q//3)
    h = q//3
    binary = [0]*h
    lifted = [0]*h
    short = [0]*(h//3)
    for j in range(2*a):
        for x in range((1 << j) | 1, 1 << (j+1), 2):
            if x % 3 == 0:
                continue
            keep = selected(x)
            for y in range(1, 1 << (2*a-j), 2):
                if y % 3 == 0:
                    continue
                stats["unit pairs"] += 1
                pos = (index[x % q]+index[y % q]) % h
                assert pos == index[x*y % q]
                if (x-y) % 4 == 0:
                    lifted[pos] = (lifted[pos]+weight(x)) % 4
                if keep and (x-y) % 8 == 0:
                    binary[pos] ^= 1
                if keep and x*y % 32 == 1:
                    assert pos % (h//3) == reduced[x*y % (q//3)]
                    short[pos % (h//3)] ^= 1
    return index, binary, lifted, short


def trace4(values, i):
    """Ramanujan trace of a monomial shift at an odd prime power."""
    d = len(values)//3
    return d*(2*values[i]-values[(i+d) % (3*d)]-values[(i+2*d) % (3*d)]) % 4


def orbit(values, shift, cube):
    """Relative trace into the decoder field, using a supplied cube root."""
    d = len(values)//3
    result = 0
    for i, phase in enumerate(cube):
        if values[(i*d-shift) % (3*d)]:
            result ^= phase
    return result


def batches():
    stats = Counter()
    decoder = Decoder(6)
    field = decoder.field
    omega = field.generator(3)
    cube = (1, omega, field.mul(omega, omega))
    conjugate = (1, cube[2], cube[1])
    for k, b in ((2, 7), (3, 9)):
        a = 2*k+1
        x, q = 2**a, 3**b
        assert q//3 < x*x < q
        h, d = q//3, q//9
        index, binary, lifted, short = rectangle(a, q, stats)
        for wheel, u in product((1, 7), range(1, 12, 2)):
            limit = isqrt(x-2)//(wheel*u)
            if not limit:
                continue
            expected = first = second = squared = corrected = truth = 0
            for t in range(1, limit+1, 2):
                w = wheel*u*t
                n = (x-1)**2-x*w*w
                bit = len(divisors(n))//2 % 2
                tag = decoder.tags[t//2]
                if bit:
                    expected ^= tag
                loc = index[n]
                shift = -loc-sign3(n)*d
                value = orbit(binary, shift, cube)
                other = orbit(binary, shift, conjugate)
                assert other == field.mul(value, value) and value ^ other == bit
                first ^= field.mul(tag, value)
                second ^= field.mul(tag, other)
                squared ^= field.mul(field.mul(tag, tag), other)
                adj = index[(n+2*h) % q]
                result = (trace4(lifted, loc)-trace4(lifted, adj))*pow(h, -1, 4) % 4
                assert result == 2*bit
                # The shorter rule assumes b = 3 mod 4.
                if b % 4 == 3:
                    shorter_shift = -loc+sign3(n)*(d//3)
                    small = orbit(short, shorter_shift, cube)
                    assert small ^ field.mul(small, small) == bit
                    stats["shorter labels"] += 1
                odd = sum(y % 2 for _, y in ideal_points(n)) % 2
                if odd:
                    truth ^= tag
                if gcd(x-1, w) % 4 == 1 and value ^ other:
                    corrected ^= tag
                stats["labels"] += 1
            assert first ^ second == expected and corrected == truth
            stats["batches"] += 1
            stats["omitted conjugate"] += first != expected
            stats["omitted first"] += second != expected
            stats["squared tags"] += (first ^ squared) != expected
    assert all(stats[key] for key in ("omitted conjugate", "omitted first", "squared tags"))
    print("Complete products", dict(stats))


def primitive(values):
    d = len(values)//3
    return [(v-values[2*d+i % d]) % 4 for i, v in enumerate(values[:2*d])]


def prefix(index, j, sign, weighted):
    """Full 8Q periods disappear. Keep the exact residual interval."""
    q = len(index)
    result = [0]*(q//3)
    for x in range(sign, pow(2, j, 8*q), 4):
        if x % 3:
            pos = index[x % q]
            result[pos] += weight(x) if weighted else 1
    return result


def reflections():
    stats = Counter()
    for b in (2, 3, 4):
        q = 3**b
        index = logs(q)
        h = q//3
        size = 2*h+4
        rows = []
        for j in range(3, 2*h+3):
            row = [0]*h
            for sign in (1, 3):
                before = prefix(index, j, sign, True)
                after = prefix(index, j+1, sign, True)
                other = prefix(index, size-j, sign, False)
                for i, (a, z) in enumerate(zip(before, after)):
                    for l, value in enumerate(other):
                        row[(i+l) % h] += (z-a)*value
            rows.append(primitive(row))
        for left, right in zip(rows[:h], rows[h:]):
            assert all((x+y) % 4 == 0 for x, y in zip(left, right))
            stats["paired shells"] += 1
            stats["nonzero pairs"] += any(left)
        for weighted in (False, True):
            factor = 1 if weighted else -1
            for j, sign in product(range(2+int(weighted), 2*h+5), (1, 3)):
                first = primitive(prefix(index, j, sign, weighted))
                next_half = primitive(prefix(index, j+h, 4-sign, weighted))
                assert all((x-factor*y) % 4 == 0 for x, y in zip(first, next_half))
                stats["prefix identities"] += 1
            j = 1+int(weighted)
            first = primitive(prefix(index, j, 1, weighted))
            next_half = primitive(prefix(index, j+h, 3, weighted))
            stats["early failures"] += any((x-factor*y) % 4 for x, y in zip(first, next_half))
    assert stats["nonzero pairs"] and stats["early failures"]
    print("Characteristic-four reflection", dict(stats))


def bounds():
    b = 209_590_343
    exponent = 2*X_BITS*arb(2).log()/arb(3).log()
    assert b-1 < exponent < b and b % 4 == 3
    assert pow(3, b-2, 16) == 3
    assert 22 > 2*9 and 32 > 2*9
    assert 2*X_BITS-3 > 30 and b > 32
    assert 8*320*10**9*365*86400 < 2**67
    print("Ternary log, b, binary extension log2 lower bound, central prefix floor",
          exponent.str(18), b, 2*X_BITS-3, X_BITS-6)


if __name__ == "__main__":
    ctx.threads = 1
    with ctx.workprec(128):
        bounds()
    aliases()
    relative_trace_checks()
    batches()
    reflections()
