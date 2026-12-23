"""Common-slope probability and geometric coefficient checks on the TF25 wheel."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from operator import xor
from time import process_time

from prime_norm_half_fiber import euler7
from prime_norm_half_jump import positive
from prime_norm_half_mix import decode_pair
from prime_norm_half_rounds import EXTRA, K_BITS, L, LOSS, PAIR, U, V
from prime_norm_half_tags import recurrence
from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_strip_singular_homogeneous_margin import Circle44
from quadratic_line_radius_strip_singular_one_word import decode as circle_decode
from theta_decode import Field, logarithms, moments, powers


N = 2*L-1
ERROR = F(".002")


def bounds(n):
    return n*U/L, n*V/L, n*(n-1)*PAIR/L**2


def credited(mean, pairs, rows, paired):
    # A word resolving a singleton or pair saves half its second-moment penalty.
    return sum((mean-pairs/(2 if i < paired else 1))*(1-mean)**i for i in range(rows))


def net(n, rows, paired):
    u, _, f = bounds(n)
    return credited(u, f, rows, paired)-LOSS-rows*n*EXTRA/L


def unbalanced(width):
    u, v, f = bounds(N)
    w, _, g = bounds(width)
    return u-f/2+(1-v)*(w-g)-LOSS-(N+width)*EXTRA/L-2*ERROR


def crossing(func, right):
    left = 1
    assert func(left) < F(1, 2) < func(right)
    while right-left > 1:
        mid = (right+left)//2
        if func(mid) > F(1, 2):
            right = mid
        else:
            left = mid
    print("bracket", left, right, float(func(left)), float(func(right)))
    return right


def scenarios():
    assert EXTRA < F("8.4e-9")
    assert net(L-1, 3, 0) < F(".46")
    for n, rows, paired, reads in ((L-1, 4, 0, 4), (L-1, 3, 2, 3),
                                   (N, 2, 1, 2), (N, 2, 2, 2)):
        value = net(n, rows, paired)
        assert value > F(".505") and value-reads*ERROR > F(".50")
        print("design", n, rows, paired, "net", float(value), "with errors", float(value-reads*ERROR))
        visits = rows*n
        size = ((rows+1)*K_BITS-32+7)//8
        for ms in (0, 1):
            path = 546_863_877*F(".0066899224")+761_534_917*F(ms, 1000)
            fixed = 10800+20*(rows+1)+F(visits, 1000)+4
            free = 290*86400-fixed-2*path
            assert free > 0
            print("price", ms, size, visits, float(free), "days per read", float(free/reads/86400))
    crossing(lambda n: net(n, 2, 1), N)
    crossing(lambda n: net(n, 2, 1)-2*ERROR, N)
    crossing(lambda n: net(n, 2, 2)-2*ERROR, N)
    # Exact quadratic vertex and integer neighbors for the backup.
    curvature = unbalanced(2)-2*unbalanced(1)+unbalanced(0)
    derivative = unbalanced(1)-unbalanced(0)-curvature/2
    assert curvature < 0
    k = int(-derivative/curvature)
    best = max((k, k+1), key=unbalanced)
    assert 1 < best < N and unbalanced(best-1) < unbalanced(best) > unbalanced(best+1)
    print("best backup", best, float(unbalanced(best)))
    crossing(unbalanced, best)


def conditional_laws():
    checks = 0
    for n in (L-1, N):
        u, v, f = bounds(n)
        for mean in (u, (u+v)/2, v):
            for a, b, c in product(range(9), repeat=3):
                if a+b+c > 8:
                    continue
                one, two, three, five = (mean*r/(8*k) for r, k in
                                          zip((a, b, c, 8-a-b-c), (1, 2, 3, 5)))
                empty = 1-one-two-three-five
                second = 2*two+6*three+20*five
                for rows, paired in ((4, 0), (3, 2), (2, 1), (2, 2)):
                    event = sum(empty**j*(one+(two if j < paired else 0)) for j in range(rows))
                    assert event >= credited(u, second, rows, paired)
                    checks += 1
        for rows, paired in ((4, 0), (3, 2), (2, 1), (2, 2)):
            # Mix two conditional laws at fixed mean, with uniform locations given count.
            k = 3 if paired == rows else 2
            bad = f/(u*(k-1))
            assert 0 < bad < 1
            g = 1-(1-u)**rows
            rare = sum(u/k*(1-u/k)**j for j in range(paired)) if k == 2 else 0
            actual = (1-bad)*g+bad*rare
            blank = (1-bad)*(1-u)+bad*(1-u/k)
            iid = sum(blank**j*(u*(1-bad)+(bad*u/k if j < paired and k == 2 else 0))
                      for j in range(rows))
            assert iid > actual
            if paired in (0, 1, rows):
                assert actual == credited(u, f, rows, paired)
            if (n, rows) in ((L-1, 4), (N, 2)):
                print("mixture", rows, paired, "true and averaged", float(actual), float(iid))
        beta = F(2*(n//2)*(n-n//2), n*(n-1))
        split = u*(2-u)-f*(2-u-beta/2)
        assert split < F(".438")
        print("half split", n, float(split))
    print("conditional laws", checks)


def decoder_tests():
    field = Field(3)
    basis = artin_schreier_basis(field)
    tags = powers(field, field.generator(), 7)
    stats = Counter()
    for a, b in product(range(128), repeat=2):
        left = [x for i, x in enumerate(tags) if a >> i & 1]
        right = [x for i, x in enumerate(tags) if b >> i & 1]
        linear = reduce(xor, left, 0)
        if linear:
            cube = reduce(xor, (field.power(x, 3) for x in left))
            pair = decode_pair(field, basis, linear, cube)
            picked = next((x for x in pair if x), None)
            success = picked in left
        else:
            picked = reduce(xor, right, 0)
            success = picked in right
        eligible = 1 <= len(left) <= 2 or not left and len(right) == 1
        assert success or not eligible
        stats["credited"] += eligible
        stats["hit"] += success
        stats["cancellation"] += bool(left) and not linear
        stats["triple aliases"] += len(left) == 3 and bool(linear) and picked is not None and not success
    # In degree three the two orbits cover all six nonconstant Fourier modes.
    assert stats["cancellation"] and not stats["triple aliases"]
    print("adaptive masks", dict(stats))
    field = Field(4)
    basis = artin_schreier_basis(field)
    aliases = 0
    for triple in combinations(range(1, 16), 3):
        linear = reduce(xor, triple)
        cube = reduce(xor, (field.power(x, 3) for x in triple))
        if not linear:
            continue
        pair = decode_pair(field, basis, linear, cube)
        if pair:
            assert not set(pair).intersection(triple)
            aliases += 1
    assert aliases
    print("degree-four triple aliases", aliases)


def binary_register(bits, n):
    """Read the ordinary reciprocal with the feedback polynomial reversed."""
    field = Field(bits)
    z = field.generator()
    assert z == 2
    tags = powers(field, z, max(n, 2*bits+2))
    assert recurrence(tags, bits) and not recurrence(tags, bits-1)
    taps = [bits-j for j in range(bits) if field.modulus >> j & 1]
    assert len(taps) == 2
    nums = [tag for tag in tags[:bits]]
    for i in range(bits):
        for j in taps:
            if i >= j:
                nums[i] ^= tags[i-j]
    print("phase", bits, "modulus", hex(field.modulus), "lags", taps, "numerator weight", sum(map(bool, nums)))
    return field, tags, nums, taps


def rows():
    widths = (7, 15)
    upper = 127+480*(11+(max(widths)-1)*12)
    norm = positive(upper)
    series = euler7((upper-7)//24)
    stats = Counter()
    for width in widths:
        field, tags, nums, taps = binary_register(width.bit_length(), width)
        for step in range(9, 13):
            gap = 20*step
            for a in range(step):
                start = 127+480*a
                tape, bad = [], []
                value = 0
                for i in range(width):
                    label = start+480*step*i
                    bit = norm[label] % 2
                    assert bit == series[(label-7)//24]
                    value = field.mul(2, value) ^ bit
                    tape.append(bit ^ reduce(xor, (tape[i-j] for j in taps if i >= j), 0))
                    bad.append(bit ^ (bad[i-taps[0]] if i >= taps[0] else 0))
                    actual = reduce(xor, (nums[j] for j in range(min(i+1, len(nums))) if tape[i-j]), 0)
                    wrong = reduce(xor, (nums[j] for j in range(min(i+1, len(nums))) if bad[i-j]), 0)
                    assert value == actual
                    stats["register"] += 1
                    stats["missing tap"] += wrong != value
                    if i == width-1:
                        full = reduce(xor, (tags[j]*series[(label-7)//24-j*gap] for j in range(width)))
                        assert full == value
                        stats["short endpoint"] += value != (full ^ tags[i]*(norm[start] % 2))
    assert stats["missing tap"] and stats["short endpoint"]
    print("norm and Euler", dict(stats))


def circle():
    for field in (Field(8), Circle44()):
        order = 2**(field.degree//2)+1
        generator = field.generator(order)
        basis = artin_schreier_basis(field)
        indices = list(range(17)) if order == 17 else [0, 1, 2, 19, L-1, L, N-2, N-1]
        tags = [field.power(generator, i) for i in indices]
        assert logarithms(field, generator, tags, order) == tuple(indices)
        started = process_time()
        count = 0
        for k in range(3):
            for selected in combinations(tags, k):
                total = reduce(xor, selected, 0)
                assert circle_decode(field, basis, total) == set(selected)
                count += 1
        print("circle", field.degree, hex(field.modulus), hex(generator), count,
              "decode CPU", round(process_time()-started, 6))
    odd = Field(4)
    omega = odd.generator(3)
    assert 1 ^ omega == odd.power(omega, 2)
    print("order three collision", 1, omega, 1 ^ omega)


def physical():
    for bits in (21, 22):
        field, _, _, _ = binary_register(bits, 2*bits+3)
        z = field.generator()
        basis = artin_schreier_basis(field)
        sites = [0, 1, 2, 7, field.order//2, field.order-2, field.order-1]
        tags = [field.power(z, i) for i in sites]
        assert logarithms(field, z, tags) == tuple(sites)
        started = process_time()
        cases = 0
        for k in (1, 2):
            for chosen in combinations(sites, k):
                a, b = moments(field, z, chosen, 2)
                pair = decode_pair(field, basis, a, b)
                assert set(pair)-{0} == {field.power(z, i) for i in chosen}
                cases += 1
        print("boundary", bits, cases, "decode and generation CPU", round(process_time()-started, 6))


if __name__ == "__main__":
    scenarios()
    conditional_laws()
    decoder_tests()
    rows()
    physical()
    circle()
