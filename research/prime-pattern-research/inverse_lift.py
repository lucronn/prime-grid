"""Small checks of the dyadic lift and the Euclidean contraction of its phases."""

from collections import Counter
from functools import reduce
from math import gcd
from operator import xor

from inverse_block import TOY_K, low_counts, missing, oriented, semiprime, small_steps
from primitive import divisors
from reciprocal_check import MUL, column_rank
from theta_decode import Field, powers


def compose(left, right):
    """Concatenate weighted words, represented by (product, marked prefix sum)."""
    a, s = left
    b, t = right
    return MUL[a][b], s ^ MUL[a][t]


def repeat(word, count):
    result = (1, 0)
    while count:
        if count & 1:
            result = compose(result, word)
        word = compose(word, word)
        count >>= 1
    return result


def floor_word(a, b, modulus, n, x, y):
    """X at lattice height floor((a*i+b)/modulus), for 0 <= i < n."""
    slope, a = divmod(a, modulus)
    intercept, b = divmod(b, modulus)
    first = repeat(y, intercept)
    x = compose(x, repeat(y, slope))
    height = (a*n+b)//modulus
    if height == 0:
        return compose(first, repeat(x, n))
    last = (modulus*height-b+a-1)//a
    middle = floor_word(modulus, modulus-b+a-1, a, height-1, y, x)
    suffix = compose(y, repeat(x, n-last))
    return compose(first, compose(middle, suffix))


def word_controls():
    field = Field(4)
    xs = powers(field, 2, 17)
    ys = powers(field, 3, 18)
    tests = 0
    for m in range(1, 17):
        for a in range(m):
            for b in range(m):
                for n in (m, m//2):
                    expected = reduce(xor, (MUL[xs[i]][ys[(a*i+b)//m]]
                                            for i in range(n)), 0)
                    word = floor_word(a, b, m, n, (2, 1), (3, 0))
                    assert word == (MUL[xs[n]][ys[(a*n+b)//m]], expected)
                    tests += 1
    print("Euclidean floor words", tests)


def lifts(base, t, d, e, h):
    for a in range(t):
        left = d+a*base
        b = (-(h+a*e)*pow(left, -1, t)) % t
        right = e+b*base
        carry, rem = divmod(h+a*e+b*d+a*b*base, t)
        assert rem == 0 and left*right+1 == carry*base*t
        yield left, right, carry


def axis_lifts(base, t, limit):
    assert limit*t < base
    counts = Counter()
    for d, e, h in oriented(base):
        a = -h*pow(e, -1, t) % t
        b = -h*pow(d, -1, t) % t
        for i, j in {(a, 0), (0, b)}:
            carry = (h+i*e+j*d)//t
            if carry <= limit:
                counts[carry] += 1
    return counts


def lift_controls():
    totals = Counter()
    field = Field(4)
    cube = powers(field, field.generator(3), 3)
    for base in (12, 24, 36, 48, 60):
        for t in (2, 4, 8, 16):
            original = sorted(oriented(base*t))
            lifted = sorted(row for d, e, h in oriented(base)
                            for row in lifts(base, t, d, e, h))
            assert lifted == original
            totals["lifted triples"] += len(lifted)
            full = reduce(xor, (cube[h % 3] for _, _, h in original), 0)
            fixed = reduce(xor, (cube[h % 3] for d, e, h in original if d+e == base*t), 0)
            assert full == fixed
            totals["cubic folds"] += 1
    for step in small_steps()[0]:
        expected = low_counts(step, 23)
        for t in (2, 4, 8):
            base = step//t
            if 23*t >= base:
                continue
            assert axis_lifts(base, t, 23) == expected
            lower = low_counts(base, 23*t)
            for k in TOY_K:
                n = step*k-1
                correction = sum(n % d == 0 for d in range(k, t*k))
                assert expected[k] == lower[t*k]+correction
                totals["coefficient comparisons"] += 1
                totals["nonzero correction"] += correction > 0
                totals["odd correction"] += correction % 2
    print("lift controls", dict(totals))


def phase_controls():
    field = Field(4)
    z = field.generator(5)
    tags = powers(field, z, 5)
    totals = Counter()
    for base in (60, 120, 180, 240):
        for t in (2, 4, 8, 16):
            omega = powers(field, field.power(z, pow(t, -1, 5)), 5)
            for d, e, h in oriented(base):
                phases = [0]*t
                for a in range(t):
                    for b in range(t):
                        weight = a*e+b*d
                        phases[(weight+a*b*base) % t] ^= omega[weight % 5]
                total = reduce(xor, phases)
                numerator = MUL[1 ^ tags[d % 5]][1 ^ tags[e % 5]]
                denominator = MUL[1 ^ omega[d % 5]][1 ^ omega[e % 5]]
                assert total and MUL[denominator][total] == numerator
                assert column_rank([phases[i:]+phases[:i] for i in range(t)]) == t
                direct = reduce(xor, (tags[k % 5] for _, _, k in lifts(base, t, d, e, h)))
                assert direct == MUL[omega[h % 5]][phases[-h % t]]
                totals["full-rank phases"] += 1
                if base % t:
                    continue
                c = -e*pow(d, -1, t) % t
                r = -h*pow(d, -1, t) % t
                x = tags[((e+d*c)//t) % 5]
                y = tags[-d % 5]
                first = tags[((h+d*r)//t) % 5]
                _, value = floor_word(c, r, t, t, (x, 1), (y, 0))
                assert MUL[first][value] == direct
                totals["contracted phases"] += 1
    print("root controls", dict(totals))


def prefix(step, length):
    result = []
    for k in range(1, length+1):
        n = step*k-1
        count = sum(x < n//x < step for x in divisors(n))
        result.append(count % 2)
    return tuple(result)


def lost_information():
    examples = {}
    by_fold, by_history = {}, {}
    for w in range(1, 1000, 2):
        step = 48*w
        if step % 5 != 1:
            continue
        bits = prefix(step, 8)
        folded = tuple(sum(bits[i::5]) % 2 for i in range(5))
        history = (prefix(step//2, 4), prefix(step//4, 4))
        for name, key, seen in (("fold", folded, by_fold), ("history", history, by_history)):
            previous, bit = seen.setdefault(key, (step, bits[2]))
            if bit != bits[2] and name not in examples:
                for h in (previous, step):
                    for t, length in ((1, 8), (2, 4), (4, 4)):
                        direct = low_counts(h//t, length)
                        assert prefix(h//t, length) == tuple(
                            direct[i] % 2 for i in range(1, length+1))
                examples[name] = previous, step, bit, bits[2]
        if "repeated" in examples:
            continue
        for k in TOY_K:
            n = step*k-1
            ds = divisors(n)
            ordinary = len(ds)//2
            unitary = sum(gcd(d, n//d) == 1 for d in ds)//2
            if (ordinary-unitary) % 2:
                for flag, count in ((False, ordinary), (True, unitary)):
                    assert low_counts(step, k, flag)[k]+missing(step, k, flag) == count
                examples["repeated"] = step, k, n, ordinary, unitary
                break
    assert len(examples) == 3
    print("counterexamples", examples)


def discriminants():
    count = 0
    for s in range(4, 10):
        t = 2**s
        for a in range(1, t//2):
            for b in range(1, t//2):
                p, q = t*a+1, t*b-1
                n = p*q
                if 4*(n+1) >= t**3:
                    break
                assert semiprime(n, t, (n+1)//t) == (p, q)
                count += 1
    print("opposite-sign pairs", count)


if __name__ == "__main__":
    word_controls()
    lift_controls()
    phase_controls()
    lost_information()
    discriminants()
