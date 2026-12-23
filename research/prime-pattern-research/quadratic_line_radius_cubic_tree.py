"""Cubic contraction of rational blocks in the primitive cyclotomic basis."""

from collections import Counter
from functools import reduce
from itertools import product
from math import isqrt
from operator import xor

from flint import ctx

from primitive import multiply
from quadratic_line_radius_box_phase import progressions, rational_tree
from quadratic_line_radius_code import Decoder
from quadratic_line_radius_orientation import selected
from theta_decode import Field


class CubicField(Field):
    """Binary polynomials modulo 1+z^h+z^(2h), where 3h is the conductor."""

    def __init__(self, conductor):
        self.conductor = conductor
        self.h = conductor//3
        self.degree = 2*self.h
        self.order = 2**self.degree-1
        self.modulus = 1 + (1 << self.h) + (1 << self.degree)
        self.mask = (1 << self.degree)-1
        self.period_mask = (1 << conductor)-1

    def phase(self, exponent):
        n = exponent % self.conductor
        if n >= self.degree:
            return (1 << (n-self.degree)) ^ (1 << (n-self.h))
        return 1 << n

    def mul(self, a, b):
        raw = multiply(a, b)
        folded = (raw & self.period_mask) ^ (raw >> self.conductor)
        top = folded >> self.degree
        return (folded & self.mask) ^ top ^ (top << self.h)


def sections(poly):
    result = [0, 0, 0]
    while poly:
        term = poly & -poly
        index, residue = divmod(term.bit_length()-1, 3)
        result[residue] |= 1 << index
        poly ^= term
    return result


def descend(base, numerator, denominator):
    """Trace a whole fraction by multiplying by the other two conjugates."""
    u, v, w = sections(numerator)
    x, y, z = sections(denominator)
    mul = base.mul
    a = mul(x, x) ^ mul(2, mul(y, z))
    b = mul(x, y) ^ mul(2, mul(z, z))
    c = mul(x, z) ^ mul(y, y)
    assert mul(x, b) ^ mul(y, a) ^ mul(2, mul(z, c)) == 0
    assert mul(x, c) ^ mul(y, b) ^ mul(z, a) == 0
    top = mul(u, a) ^ mul(2, mul(v, c) ^ mul(w, b))
    bottom = mul(x, a) ^ mul(2, mul(y, c) ^ mul(z, b))
    return top, bottom


def node(field, count, length, a, b, c, d):
    """One numerator pair for sum_i z^(a+bi) G_length(z^(c+di))."""
    leaves = [([1, field.phase(d*i)], [field.phase(b*i)], [field.phase((b+d*length)*i)])
              for i in range(count)]

    def evaluate(poly):
        result = 0
        for coefficient in reversed(poly):
            result = field.mul(field.phase(c), result) ^ coefficient
        return result

    den, left, right = map(evaluate, rational_tree(field, leaves))
    assert den != 0
    top = left ^ field.mul(field.phase(c*length), right)
    return field.mul(field.phase(a), top), den


def geometric(field, step, length):
    return reduce(xor, (field.phase(step*i) for i in range(length)), 0)


def cofactor(d, start, step, length, label, modulus):
    digit = (label-d*start)*pow(d*step, -1, modulus) % modulus
    end = (digit-length) % modulus
    return digit, (length+end-digit)//modulus


def separated(field, rows, start, step, length, label, modulus, stats):
    total = 0
    count = modulus//3
    for i in range(min(count, len(rows))):
        d = rows[i]
        digit, size = cofactor(d, start, step, length, label, modulus)
        e = start+step*digit
        first = geometric(field, rows.step//3*e, len(rows[i::count]))
        second = geometric(field, step*d, size)
        shift = field.phase((d*e-label)//modulus)
        total ^= field.mul(shift, field.mul(first, second))
        if modulus >= field.conductor and size > 1 and len(rows[i::count]) > 1:
            stats["two long sides"] += 1
    return total


def trace_block(fields, rows, start, step, length, label, stats):
    field = fields[-1]
    period = field.conductor
    a, b = rows.start*start-label, rows.step*start
    c, d = rows.start*step, rows.step*step
    numerator, den = node(field, len(rows), length, a, b, c, d)
    stats["blocks"] += 1
    for level in reversed(range(len(fields))):
        base = fields[level]
        modulus = period//base.conductor
        direct = 0
        norm = 1
        clipped = wrong_offset = wrong_length = 0
        for row in rows:
            norm = base.mul(norm, 1 ^ base.phase(row*step))
            for j in range(length):
                exponent = row*(start+step*j)-label
                if exponent % modulus == 0:
                    direct ^= base.phase(exponent//modulus)
            digit, size = cofactor(row, start, step, length, label, modulus)
            shift = base.phase((row*(start+step*digit)-label)//modulus)
            line = geometric(base, row*step, size)
            clipped ^= base.mul(shift, line)
            wrong_offset ^= base.mul(base.phase((row*start-label)//modulus), line)
            wrong_length ^= base.mul(shift, geometric(base, row*step, length//modulus))
        assert den == norm and numerator == base.mul(direct, den) and clipped == direct
        stats["node checks"] += 1
        stats["offset errors"] += wrong_offset != direct
        stats["length errors"] += wrong_length != direct
        if modulus == 3:
            digit, size = cofactor(rows.start, start, step, length, label, 3)
            compact = node(base, len(rows), size, (a+c*digit)//3, (b+d*digit)//3, c, d)
            assert compact == (numerator, den)
            stats["unsplit contractions"] += 1
        if modulus >= 3 and modulus*3 >= base.conductor:
            value = separated(base, rows, start, step, length, label, modulus, stats)
            if modulus >= base.conductor:
                assert value == direct
                stats["separations"] += 1
            else:
                stats["early errors"] += value != direct
        if level:
            numerator, den = descend(fields[level-1], numerator, den)
    assert den == fields[0].power(1 ^ fields[0].phase(c), len(rows))
    return fields[0].mul(numerator, fields[0].inverse(den))


def all_blocks(a, step):
    for j in range(1, 2*a):
        for progression in progressions(j):
            for offset in range(3):
                rows = progression[offset::3]
                if not rows or rows.start % 3 == 0:
                    continue
                start = 1 if step == 2 else rows.start % 4
                length = len(range(start, 2**(2*a-j), step))
                if not length:
                    continue
                block = isqrt(len(rows)-1)+1
                for i in range(0, len(rows), block):
                    yield rows[i:i+block], start, step, length


def full_trace(fields, blocks, label, step, a, stats):
    base = fields[0]
    full = units = 0
    raw = []
    reduced = []
    for rows, start, q, length in blocks:
        full ^= trace_block(fields, rows, start, q, length, label, stats)
        for d in rows:
            for e in range(start, start+q*length, q):
                offset = d*e-label
                raw.append(offset)
                if e % 3:
                    reduced.append(offset)
                    units ^= fields[-1].phase(offset)
    # A direct trace in the primitive polynomial basis keeps every third digit.
    for _ in range(len(fields)-1):
        units = sections(units)[0]
    assert full == units
    shifted = base.mul(full, base.phase(-1)) >> 1
    conductor = fields[-1].conductor
    terms = []
    for offsets in (raw, reduced):
        contributions = [len(offsets) % 2]
        for field in fields:
            value = reduce(xor, (field.phase(h) for h in offsets), 0)
            degree = field.degree
            while degree > 2:
                value = sections(value)[0]
                degree //= 3
            trace = value >> 1
            assert trace == sum(h % field.h == 0 and h % field.conductor != 0 for h in offsets) % 2
            contributions.append(trace)
        terms.append(contributions)
    assert terms[0][2:] == terms[1][2:]
    assert terms[0][0] ^ terms[0][1] == terms[1][0] ^ terms[1][1]
    assert terms[0][0] == (0 if step == 2 else (a+1) % 2)
    assert terms[1][0] == (a % 2 if step == 2 else 1)
    actual = reduce(xor, terms[0])
    expected = sum(selected(d) for d in range(1, label+1, 2) if label % d == 0) % 2
    assert terms[0][-1] == full >> 1 and actual == expected
    assert shifted == sum(h % conductor in (0, 2*conductor//3) for h in raw) % 2
    if step == 4:
        assert shifted == expected
    stats["all-conductor checks"] += 1
    stats["changed base terms"] += terms[0][0] != terms[1][0]
    return actual if step == 2 else shifted


def batch_checks():
    stats = Counter()
    tags = Decoder(3).tags
    for a in (3, 4, 5):
        width = 2**a
        fields = [CubicField(3)]
        while fields[-1].conductor <= width**2:
            fields.append(CubicField(3*fields[-1].conductor))
        for field in fields:
            assert field.phase(field.h) != 1 and field.power(2, field.conductor) == 1
        inputs = {q: list(all_blocks(a, q)) for q in (2, 4)}
        for w in range(1, isqrt(width-2)+1, 2):
            words = {q: 0 for q in inputs}
            labels = 0
            for t in range(1, isqrt(width-2)//w+1, 2):
                label = (width-1)**2-width*(w*t)**2
                if not label % 3:
                    stats["nonunit labels"] += 1
                    continue
                for step, blocks in inputs.items():
                    if full_trace(fields, blocks, label, step, a, stats):
                        words[step] ^= tags[t//2]
                labels += 1
            assert words[2] == words[4]
            stats["labels"] += labels
            stats["batches"] += bool(labels)
            stats["nonzero words"] += bool(words[4])
    print("Cubic trace", dict(stats))
    assert stats["offset errors"] and stats["length errors"]


def controls():
    stats = Counter()
    for conductor, first, step, length in product((1, 3, 9, 27), (3, 1), (2, 4), (4, 5)):
        field = CubicField(max(3, conductor))
        start = first % step
        direct = observed = dropped = poles = 0
        for d in range(first, first+120, 4):
            phase = field.phase(d*start % conductor)
            ratio = field.phase(d*step % conductor)
            direct ^= reduce(xor, (field.phase(d*(start+step*i) % conductor)
                                   for i in range(length)), 0)
            if ratio == 1:
                poles += 1
                observed ^= phase if length % 2 else 0
            else:
                value = field.mul(1 ^ field.power(ratio, length), field.inverse(1 ^ ratio))
                dropped ^= field.mul(phase, value)
                observed ^= field.mul(phase, value)
        assert observed == direct
        stats["pole omissions"] += dropped != direct
        stats["repeated poles"] += poles > 1
        stats["pole controls"] += 1
    fields = [CubicField(p) for p in (3, 9, 27)]
    for step in (2, 4):
        trace_block(fields, range(1, 181, 6), 1, step, 25, 13, stats)
        before = stats["early errors"]
        trace_block(fields, range(1, 13, 6), 1, step, 4, 13, stats)
        assert stats["early errors"] == before+1
    # Planted aliases in shell j=6 at X=128.
    for e, shift, label in ((251, 1, 5633), (133, -1, 3769)):
        h = 127*e-label
        assert selected(127) and e < 256 and label % 4 == 1 and label % 3
        assert (h+shift*6561) % 6561 == 0 and (h+shift*6561) % 19683 != 0
        assert (127 % 4 == e % 4) == (shift == 1)
        stats["planted aliases"] += 1
    print("Pole and midpoint controls", dict(stats))
    assert stats["two long sides"] and stats["early errors"]
    assert stats["repeated poles"] and stats["pole omissions"]


if __name__ == "__main__":
    ctx.threads = 1
    batch_checks()
    controls()
