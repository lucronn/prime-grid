"""Trace states in a selected dyadic progression at a power of three."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt

from flint import ctx

from quadratic_line_radius_code import Decoder
from quadratic_line_radius_orientation import selected


def power_three(limit):
    value = 1
    while 3*value <= limit:
        value *= 3
    return value


def labels(width, w):
    last = isqrt(width-2)//w
    return [(width-1)**2-width*(w*t)**2 for t in range(1, last+1, 2)]


def tag_moments(count):
    prime = 65537
    points = [(2*j+1)**2 % prime for j in range(count)]
    center = sum(points)*pow(count, -1, prime) % prime
    return tuple(sum((x-center)**k for x in points) % prime for k in (2, 3))


def target():
    a = 166_096_417
    assert Fraction(2*a+3, 26)+356_000 < 13_133_000
    assert Fraction(5*a+8, 52)+356_000 < 16_327_000
    assert 64*3 < 2**8 and 432*3 < 2**11
    assert 26+3+13_133_000 < a-12
    rank = a-9-13-13_133_000
    scale = (a+1)//2
    classes = a-9-(1+26+4+scale+16_327_000)
    assert rank > 152_963_390 and classes > 66_700_000
    moments = tag_moments(8192)
    assert all(moments)
    print("Target rank and class exponent floors, tag moments", rank, classes, moments)


def indexed(width, period, q, value, stats):
    # Normalize the two linear frequencies by the second modulo q.
    # The mixed frequency forces the sign of the scaling modulo three.
    residual = period//q
    seen = set()
    for i in range(q):
        d = 2*width+5+16*i
        if d % 3 == 0:
            continue
        e = 1+4*((value*pow(d, -1, q)-1)*pow(4, -1, q) % q)
        assert d+16*q < 5*width//2 and e+4*q < width//2
        first = (d*e-value)//q
        freq = (16*e, 4*d, 64*q)
        for row, col in product(range(2), repeat=2):
            de = (d+16*q*row)*(e+4*q*col)
            assert de % q == value % q
            assert ((de-value)//q-first) % residual == (
                freq[0]*row+freq[1]*col+freq[2]*row*col) % residual
        inv = pow(freq[1], -1, residual)
        key = (freq[0]*inv % residual, freq[2]*inv % residual)
        assert key not in seen
        seen.add(key)
    assert len(seen) == 2*q//3
    stats["indexed classes"] += len(seen)


def sparse_rank(field, rows):
    basis = {}
    for row in rows:
        data = row.copy()
        while data:
            index = min(data)
            x = data[index]
            if index not in basis:
                inv = field.inverse(x)
                basis[index] = {i: field.mul(c, inv) for i, c in data.items()}
                break
            for i, c in basis[index].items():
                value = data.get(i, 0) ^ field.mul(c, x)
                if value:
                    data[i] = value
                else:
                    del data[i]
    return len(basis)


def rows_at_phase(width, period, q, values, decoder, cube, stats):
    residual = period//q
    degree = residual//3
    assert pow(2, 32*degree, residual) == 1
    assert pow(2, 32*(degree//3), residual) != 1
    tags = decoder.tags[:len(values)]
    # A literal equality of exponents modulo the phase degree is needed
    # before any pair can cancel, even if one coefficient is a cube twist.
    table = {}
    good = {}
    incidence = Counter()
    for d in range(2*width+33, 5*width//2, 128):
        assert selected(d) and d % 4 == 1
        if d % 3 == 0:
            continue
        # The extra planted target d*1 should contribute exactly at e=1.
        planted = [e for e in range(1, width//2, 4)
                   if e % 3 and d*(e-1) % (period//3) == 0]
        assert planted == [1]
        stats["plants"] += 1
        row = {}
        sources = {}
        groups = []
        trace = 0
        clean = True
        inverse = pow(d, -1, q)
        for k, value in enumerate(values):
            assert value % 3 and value % 4 == 1
            start = 1+4*((value*inverse-1)*pow(4, -1, q) % q)
            cofs = list(range(start, width//2, 4*q))
            direct = [e for e in range(1, width//2, 4) if (d*e-value) % q == 0]
            assert direct == cofs and 2 <= len(cofs) <= 6
            if value % d == 0:
                assert value//d in cofs
                trace ^= tags[k]
                stats["target hits"] += 1
            group = []
            for e in cofs:
                assert e % 3
                power = (d*e-value)//q
                assert power % 4 == 0 and abs(power) < 4*degree
                group.append(power % residual)
                twist, index = divmod(power, degree)
                if index in sources:
                    h, prev = sources[index]
                    rhs = d*(e-prev)-(value-values[h])
                    assert rhs % (4*(period//3)) == 0 and h != k
                    stats["within-row collisions"] += 1
                    clean = False
                sources[index] = k, e
                row[index] = row.get(index, 0) ^ cube[k][twist % 3]
                stats["phase terms"] += 1
            groups.append(tuple(group))
        assert row.get(0, 0) == trace
        table[d] = {i: x for i, x in row.items() if x}
        if clean:
            assert len(table[d]) == sum(map(len, groups))
            good[d] = groups
            incidence.update(table[d].keys())
    rank = sparse_rank(decoder.field, table.values())
    assert good and rank*max(incidence.values()) >= len(good)
    stats["rows"] += len(table)
    stats["collision-free rows"] += len(good)
    stats["rank"] += rank
    return good


def orbit_checks(width, period, q, values, good, stats):
    residual = period//q
    assert all(tag_moments(len(values)))
    diff = values[0]-values[1]
    bound = isqrt(2*width)
    for d, left in good.items():
        for other, right in good.items():
            allowed = set()
            if list(map(len, left)) != list(map(len, right)):
                continue
            for sign in (1, -1):
                power = sign*other*pow(d, -1, residual) % residual
                if power % 3 != 1:
                    continue
                start = 0 if sign == 1 else -1
                shift = (right[0][start]-power*left[0][0]) % residual
                if not all(tuple((x*power+shift) % residual for x in a) == b[::sign]
                           for a, b in zip(left, right)):
                    continue
                allowed.add((power, shift))
                constant = sign*diff*pow(d, -1, period) % period
                y = (diff*pow(other, -1, period)-constant) % period
                if y > period//2:
                    y -= period
                assert abs(y) < width
                factor = min(range(1, bound+1),
                             key=lambda c: abs((c*constant+period//2) % period-period//2))
                rem = (factor*constant+period//2) % period-period//2
                assert abs(rem)*bound <= period
                num = other*(rem+factor*y)
                k, extra = divmod(num-factor*diff, period)
                assert not extra and num and abs(k) < 5*bound
                assert num*num < 256*width**5
                stats["affine matches"] += 1
            assert bool(allowed) or d != other
            if width <= 2048:
                # No step-ratio hypothesis here. Sweep the actual Frobenius subgroup.
                sweep = set()
                power = 1
                for _ in range(residual//3):
                    for sign in (1, -1):
                        y = right[0][::sign]
                        shift = (y[0]-power*left[0][0]) % residual
                        if (power*left[0][1]+shift) % residual != y[1]:
                            continue
                        if all({(x*power+shift) % residual for x in a} == set(b)
                               for a, b in zip(left, right)):
                            sweep.add((power, shift))
                    power = power*(2**32 % residual) % residual
                assert allowed == sweep
                stats["swept pairs"] += 1


def aliases():
    for a in (5, 7, 9, 11):
        width = 2**a
        period = 3*power_three(width**2)
        for value in labels(width, 1):
            for sign in (1, -1):
                alias = value+sign*2*(period//3)
                if not 0 < alias < 2*width**2:
                    continue
                for i in range(1, isqrt(alias)+1, 2):
                    if alias % i:
                        continue
                    for d in (i, alias//i):
                        e = alias//d
                        if selected(d) and e < width**2//(1 << (d.bit_length()-1)):
                            assert d % 3 and e % 3 and (d-e) % 4 == 2
                            return width, value, d, e, period
    raise AssertionError("Missing odd-only alias")


def replay():
    decoder = Decoder(8192)
    field = decoder.field
    omega = field.generator(3)
    cube = [(tag, field.mul(tag, omega), field.mul(tag, field.power(omega, 2)))
            for tag in decoder.tags[:46]]
    assert field.power(omega, 3) == 1 and omega != 1
    stats = Counter()
    for a, w in product((9, 11, 13), (1, 3)):
        width = 2**a
        period = 3*power_three(width**2)
        q = power_three(width//16)
        values = labels(width, w)
        indexed(width, period, q//9, values[0], stats)
        states = rows_at_phase(width, period, q, values, decoder, cube, stats)
        orbit_checks(width, period, q, values, states, stats)
    print("Primitive states", dict(stats))
    print("Odd-only alias X,N,d,e,M", aliases())


if __name__ == "__main__":
    ctx.threads = 1
    target()
    replay()
