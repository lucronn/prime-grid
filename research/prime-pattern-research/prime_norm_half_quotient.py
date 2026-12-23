"""Single-denominator weighted parity, local degree accounting and signed rectangle tests."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod

from prime_norm_half_jump import first, positive, second
from prime_norm_half_mix import price
from theta_decode import Field


def ord2(value):
    assert value
    return (value & -value).bit_length()-1


def parity(numerator, denominator):
    if not numerator:
        return 0
    shift = ord2(denominator)
    assert ord2(numerator) >= shift
    return (numerator >> shift) & 1


def regular(e, z):
    half = z//2
    return half*(e+half), e*e-e*half+half*half


def equality():
    stats = Counter()
    for b in range(2, 11):
        z = 2**b
        for e in range(-3*z, 3*z+1):
            assert parity(*regular(e, z)) == (e % z == 0)
            stats["regular"] += 1
            if abs(e) < z:
                assert parity(z, e+z) == (e == 0)
                stats["box"] += 1
                stats["short errors"] += parity(*regular(e, z//2)) != (e == 0)
            elif e == -z:
                stats["poles"] += 1
    print("equality", dict(stats))


def quotient(x, gap, m, j, z):
    numerator = (-1)**m*z*prod(range(j+1, m+1))*gap**(m-j)
    denominator = prod(x-i*gap for i in range(j, m+1))
    return numerator, denominator


def differences():
    stats = Counter()
    for n in (2, 4, 8, 16):
        m = n-1
        for gap in (3, 8, 20):
            z = 2**10
            for e in range(-gap, n*gap+1, max(1, gap//4)):
                x = z+e
                for j in range(n):
                    direct = sum(F((-1)**i*comb(m, i)*comb(i, j)*z, x-i*gap) for i in range(j, n))
                    a, b = quotient(x, gap, m, j, z)
                    assert F(a, b) == direct
                    assert parity(a, b) == int(e % gap == 0 and 0 <= e//gap < n and (e//gap & j) == j)
                    assert a*prod(x-i*gap for i in range(j))*direct.denominator == (
                        prod(x-i*gap for i in range(n))*direct.numerator)
                    stats["terms"] += 1
                    stats["unsigned errors"] += direct < 0
    assert stats["unsigned errors"]
    print("partial fractions", dict(stats))


def basis_tags(field, bits):
    tags = {0: 1}
    for a in range(bits):
        x = 1 << a
        tags[x] = (x << 1) ^ (field.power(x, 3) << 23)
        for b in range(a):
            y = 1 << b
            cross = field.mul(field.mul(x, x), y) ^ field.mul(x, field.mul(y, y))
            assert cross
            tags[x+y] = cross << 23
    return tags


def read_row(start, gap, size, tags, stats):
    k = 8
    z = 2**(2*k-2)
    m = size-1
    constants = {j: (-1)**m*z*factorial(m)//factorial(j)*gap**(m-j) for j in tags}
    answer = 0
    for r, s in product(range(-32, 32), range(-16, 16)):
        e = first(r)+second(s)-start
        x = z+e
        assert -z < e-m*gap and e < z
        prefix = [1]
        for i in range(size):
            prefix.append(prefix[-1]*(x-i*gap))
        for j, word in tags.items():
            if parity(constants[j]*prefix[j], prefix[-1]):
                answer ^= word
        stats["box positions"] += 1
    return answer


def rows():
    field = Field(22)
    a_tags = basis_tags(field, 2)
    b_tags = [{1: 1 << 23}, {0: 2 << 23, 1: 1 << 23}]
    norms = positive(127+480*(3+3*11))
    stats = Counter()
    for delta in (5, 7, 9, 11):
        partial = {}
        for row, tags in enumerate([a_tags]+b_tags):
            for a in range(4):
                n = 4 if row == 0 else 2
                start = 127+480*a
                partial[row, a] = read_row((start-31)//32, 15*delta, n, tags, stats)
        for origins in product(range(4), repeat=3):
            direct = reply = 0
            for row, a in enumerate(origins):
                reply ^= partial[row, a]
                for i in range(4 if row == 0 else 2):
                    label = 127+480*(a+i*delta)
                    if norms[label] & 1:
                        if row == 0:
                            direct ^= 1 ^ (i << 1) ^ (field.power(i, 3) << 23)
                        else:
                            direct ^= (i+2*(row-1)) << 23
            assert direct == reply
            stats["answers"] += 1
            stats["cross omissions"] += norms[127+480*(origins[0]+3*delta)] % 2
    assert stats["cross omissions"]
    tags = basis_tags(field, 22)
    for i in [0, 2**22-1, 0x1c71c7]+[2**a+2**b for a, b in combinations(range(22), 2)]:
        word = 0
        for j, mask in tags.items():
            if i & j == j:
                word ^= mask
        assert word == 1 ^ (i << 1) ^ (field.power(i, 3) << 23)
        stats["physical tags"] += 1
    print("rows", dict(stats))


def local(poly, center, step):
    """Expand Q(center + step*t) and remove the common 2-power."""
    coefficients = [sum(poly[i]*comb(i, j)*center**(i-j) for i in range(j, len(poly)))*step**j
                    for j in range(len(poly))]
    content = min(ord2(c) for c in coefficients if c)
    return max(j for j, c in enumerate(coefficients) if (c >> content) % 2)


def multiply(left, right):
    poly = [0]*(len(left)+len(right)-1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            poly[i+j] += x*y
    return poly


def degree():
    stats = Counter()
    for low in product(range(-2, 3), repeat=4):
        poly = [*low, 1]
        for h in (1, 2, 4, 8):
            for center in range(h):
                first_child = local(poly, center, 2*h)
                second_child = local(poly, center+h, 2*h)
                parent = local(poly, center, h)
                assert first_child+second_child <= parent
                stats["splits"] += 1
                stats["strict"] += first_child+second_child < parent
    for n, gap in product((2, 4, 8), (3, 12, 40)):
        step = n*(gap & -gap)
        z = 32*step
        linear, quadratic = [1], [1]
        for i in range(n):
            a = i*gap
            linear = multiply(linear, [z-a, 1])
            quadratic = multiply(quadratic, [a*a+a*z//2+z*z//4, -2*a-z//2, 1])
        for poly, weight in ((linear, 1), (quadratic, 2)):
            assert all(local(poly, i*gap, step) == weight for i in range(n))
            assert len(poly)-1 == n*weight
            stats["sharp"] += 1
        assert len({i*gap % (step//2) for i in range(n)}) == n//2
        # The integer-valued polynomial binom(t−1,n−1) up to sign is
        # one at zero and zero at the other n−1 successive integers.
        assert [prod(k-i for k in range(1, n))//factorial(n-1) for i in range(n)] == [1]+[0]*(n-1)
        stats["aliases"] += 1
    print("degrees", dict(stats))


def antiderivatives():
    stats = Counter()
    polys = [(a, b, c) for a, b, c in product(range(-2, 3), repeat=3) if a or b or c]
    values = {p: [p[0]+p[1]*j+p[2]*j*j for j in range(16)] for p in polys}
    for denominator, ds in values.items():
        if not all(ds):
            continue
        for numerator, ns in values.items():
            if any(n and ord2(n) < ord2(d) for n, d in zip(ns, ds)):
                continue
            word = [parity(n, d) for n, d in zip(ns, ds)]
            varying = {j for j in range(8) if word[j] != word[j+8]}
            assert len(varying) <= local(numerator, 0, 1)+local(denominator, 0, 1)
            for j in varying:
                assert local(numerator, j, 8) or local(denominator, j, 8)
            stats["integral quotients"] += 1
            stats["changing residues"] += len(varying)
    # A jump at the first transition only needs to change one class.
    boundary = [parity(16, j+16) for j in range(16)]
    assert boundary == [1]+[0]*15
    assert sum(boundary[j] != boundary[j+8] for j in range(8)) == 1
    # Use the same fixed signed rectangle on all rows. The toy step
    # 3840/32 is a multiple of eight on both coordinate axes.
    for starts in ((0, 1, 2), (1, 1, 2), (3, 3, 3)):
        labels = [127+3840*(a+i) for a, n in zip(starts, (4, 2, 2)) for i in range(n)]
        for axis in (0, 1):
            for fixed in (range(-16, 16) if axis == 0 else range(-32, 32)):
                interval = range(-32, 32) if axis == 0 else range(-16, 16)
                jumps = []
                for moving in interval:
                    r, s = (moving, fixed) if axis == 0 else (fixed, moving)
                    jumps.append(labels.count(31+32*(first(r)+second(s))) % 2)
                prefix = [0]
                for value in jumps:
                    prefix.append(prefix[-1] ^ value)
                for index, jump in enumerate(jumps):
                    if not jump:
                        continue
                    assert index >= 7 and index+8 <= len(jumps)
                    assert all(prefix[j] != prefix[j+8] for j in range(index-7, index+1))
                    stats["isolated jumps"] += 1
                    if sum(jumps) == 1:
                        # Put the sole jump at the first position of the line.
                        assert sorted(jumps, reverse=True) == [1]+[0]*(len(jumps)-1)
                        stats["one-jump reorderings"] += 1
    assert stats["isolated jumps"] and stats["changing residues"]
    print("antiderivatives", dict(stats))


def physical():
    k = 166_096_420
    total = 2**23
    net = price(2**22, 2**21)
    assert net > F(".502") and total == 2**22+2*2**21
    assert F(total**2, 2**112)+F(1, 2**91) < F(1, 2**65)
    assert 456-112-1 > 0
    assert (2*k-6)+22-67 == 332_192_789
    print("net, active slots, two degrees", float(net), total-1, total-1, 2*(total-1))
    for linear, io in ((F(".001"), 80), (0, 16)):
        budget = (365-75)*86400-10800-io-F(total, 1000)
        budget -= 2*(546_863_877*F(".0066899224")+761_534_917*linear)
        print("seconds, hours per mask", int(budget), float(budget/(297*3600)))


if __name__ == "__main__":
    equality()
    differences()
    rows()
    degree()
    antiderivatives()
    physical()
