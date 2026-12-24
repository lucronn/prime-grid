"""Check scaled verification equations on reduced signed quadratic ideals."""

from math import gcd
from random import Random

from gfn_family_four_sign_rotate import U, grid, power, units


def multiply(x, y, p):
    a, b = x
    c, d = y
    return (a*c+2*b*d) % p, (a*d+b*c) % p


def raised(x, e, p):
    out = (1, 0)
    for bit in bin(e)[2:]:
        out = multiply(out, out, p)
        if bit == "1":
            out = multiply(out, x, p)
    return out


def equal(x, y, generator):
    return power.agrees((x[0]-y[0], x[1]-y[1]), generator, 0)


def exponent(row, first, width, count):
    weight_sum = (1 << count)-1 if row else count
    return ((1 << width)-(1 << row))*weight_sum+(1 << (first+row*count))-1


def check(row, generator, samples, chunks, first, width, scale=(1, 0)):
    p = generator[2]
    count = len(chunks)-1
    acc = (1, 0)
    for sample in samples[1:-1]:
        if row:
            acc = multiply(acc, acc, p)
        acc = multiply(acc, sample, p)
    correction = 0
    for chunk in chunks:
        correction = (correction << row)+chunk
    a = raised(acc, (1 << width)-(1 << row), p)
    b = raised(samples[0], 1 << (first+row*count), p)
    right = multiply(multiply(a, b, p), (pow(3, correction, p), 0), p)
    left = multiply(samples[-1], raised(scale, exponent(row, first, width, count), p), p)
    return equal(left, right, generator)


def mixed():
    first, width, count = 1552, 1584, 661
    assert first+width*count == 1 << 20
    rng = Random(20261223907)
    chunks = (rng.getrandbits(first),)+tuple(rng.getrandbits(width) for _ in range(count))
    whole = int("".join(format(c, f"0{first if i == 0 else width}b")
                        for i, c in enumerate(chunks)), 2)
    cases = ((14, 6, 8, 1), (22, 9, 8, -1), (48, 2, 16, 1))
    for k, (x, y, m, sign) in enumerate(cases):
        generator = power.components(x, y, m)[power.SIGNS.index(sign)]
        a, b, p = generator
        common = gcd(a, b)
        assert common > 1 and gcd(3*U, p) == 1
        assert power.agrees((p//common, 0), generator, 0)
        radix = grid.eighth(x, y)
        inverse = raised(radix, m//2-1, p)
        scale = multiply(units.unit(k, inverse=True), (-U*inverse[0], -U*inverse[1]), p)
        state = 1
        samples = [scale]
        for i, chunk in enumerate(chunks):
            state = pow(state, 1 << (first if i == 0 else width), p)*pow(3, chunk, p) % p
            samples.append(multiply((state, 0), scale, p))
        assert state == pow(3, whole, p)
        data = tuple(samples)
        altered = data[:-1]+((data[-1][0]+1, data[-1][1]),)
        for row in (0, 1):
            assert check(row, generator, data, chunks, first, width, scale)
            assert not check(row, generator, altered, chunks, first, width, scale)
        print("Signed case, k, generator gcd", x, y, sign, k, common)
    squares = products = 0
    for row in (0, 1):
        e = exponent(row, first, width, count)
        squares += e.bit_length()-1
        products += e.bit_count()-1
    print("Independent scale setup squares and products", squares, products)
    print("Archived seconds per mixed segment, two extra products, scale setup",
          57.710212359, 2*.011020750, squares*.006885231+products*.011020750)


def failures():
    generator = (7, 0, 49)
    zero, one = (0, 0), (1, 0)
    partial = (4, 6)
    assert equal(multiply(partial, partial, 49), partial, generator)
    assert not equal(partial, zero, generator) and not equal(partial, one, generator)
    bad_unit = (one, (3, 0), (3, 0), (729, 0))
    other = (17, 0, 289)
    assert not equal(bad_unit[-1], one, other)
    for row in (0, 1):
        for x in (partial, zero):
            assert check(row, generator, (one, x, x), (0, 0), 1, 2)
        assert check(row, other, bad_unit, (0, 0, 0), 2, 2)
    print("Accepted partial component, zero without guard, three-error unit", partial, zero, bad_unit[-1])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("The replay requires assertions")
    failures()
    mixed()
