"""Exact small-vector exclusions and Lucas neighbors of a sphere path."""
from hashlib import sha256
from math import isqrt, log2
from time import process_time

import numpy as np
from flint import acb, arb, ctx, fmpz, fmpz_mat

from grid_parallel_sqactual import SEEDS
from grid_parallel_sqfamily import INDEX, POWER, power, predicted_small
from grid_parallel_sqfold import SPLIT, lucas, normalized_class, reflection_rows, screen
from grid_record_ternary_witness import noncube, primary
from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree

SOURCE = (POWER, 3, 5, 29)
BASE = 8_390_001
SHIFT = (POWER-BASE)//2
MATCH = 1_000_000
WIDTH = 1 << 20
ROW = (-7_790_000, 22_400_685)
DEN = 10_302_889


def source_pair(seed, modulus):
    e, degree, u, p = seed
    if p == 0:
        return power((1, 1), e, 2, modulus)
    return predicted_small(e, u, p, e//degree, modulus)


def margin(coefficients, scale, modulus, squared_bound):
    """Prove a length bound by exact ratios of leading Gram determinants."""
    dim = len(coefficients)+1
    basis = []
    for i, coeff in enumerate(coefficients):
        row = [0]*(dim-1) + [-coeff]
        row[i] = scale
        basis.append(row)
    basis.append([0]*(dim-1)+[modulus])
    basis = fmpz_mat(basis)
    reduced, transform = basis.lll(transform=True)
    assert abs(transform.det()) == 1 and transform*basis == reduced
    gram = reduced*reduced.transpose()
    previous = 1
    gaps = []
    for n in range(1, dim+1):
        det = fmpz_mat([[gram[i, j] for j in range(n)] for i in range(n)]).det()
        assert det > previous*squared_bound
        gaps.append((det//(previous*squared_bound)).bit_length()-1)
        previous = det
    return min(gaps)


def ternary(seed, height_bits, trits, shift_bits=0, ordinary=False):
    modulus = fmpz(3)**trits
    coeff = source_pair(seed, modulus)
    height = fmpz(1) << height_bits
    scale = fmpz(1) << shift_bits
    if not ordinary:
        scale *= height
    bound = (69 if ordinary else 132)*height**2*scale**2
    return margin(coeff, scale, modulus, bound)


def exclusions():
    for seed in (*SEEDS, (POWER, 1, 1, 0)):
        values = [ternary(seed, 1839, 3500, ordinary=True),
                  ternary(seed, 1839, 4660), ternary(seed, 1839, 4700, 32)]
        print("Seed, squared-length margins in bits", seed, values)
    print("Large height and offset, squared-length margin",
          ternary(SOURCE, 65536, 210000, 65536))
    height = fmpz(1) << 1839
    limit = fmpz(1) << 18480
    gaps = []
    for q in list(small_primes(4096))[2:]:
        r = int(18480/log2(q))+1
        modulus = fmpz(q)**r
        assert modulus//q < limit < modulus
        a, b = source_pair(SOURCE, modulus)
        coeff = (a*a%modulus, a*b%modulus, b*b%modulus)
        gaps.append(margin(coeff, height**2, modulus, 1799*height**8))
    total = 3+(fmpz(3)**4659).bit_length()+18480*len(gaps)
    assert len(gaps) == 562 and total == 10_393_148
    print("Quadratic moduli, least margin bits, joint smooth-part cap", len(gaps),
          min(gaps), total)


def small_checks():
    assert ternary((33, 3, 5, 29), 2, 15) > 0
    a, b = 5, 1
    for _ in range(5):
        a, b = -2*a-145*b, 5*a-2*b
    assert a*a+29*b*b == 2*3**33
    direct = 0
    for h in range(1, 5):
        for u in range(-2*h, 2*h+1):
            for v in range(-8*h, 8*h+1):
                for g in range(1, 8*h+1):
                    assert (a*u+b*v-h*g) % 3**15
                    direct += 1
    f, a = 7, 19
    y = 3**a
    total = 2*3**f
    radius = isqrt(total)//2*2
    js = np.arange(-radius, radius+1, 2, dtype=np.int64)
    found = []
    for j in js:
        n = fmpz(total*y*y-(1+int(j)*y)**2)
        assert bool(n.is_prime()) == lucas(n)
        found.append(bool(n.is_prime()))
    print("Small exclusions, Lucas checks, primes", direct, len(js), sum(found))


def cell_check():
    width = 512
    mod = 4*width
    rows = reflection_rows(width)
    current = np.zeros(width**2, dtype=np.uint8)
    current[0] = 1
    previous = current.copy()
    residue = POWER%(2*width)
    depth = min(residue, 2*width-residue)//2
    for _ in range(depth):
        for row in rows:
            previous[row] ^= current
        previous, current = current, previous
    projection = np.bitwise_xor.reduce(current.reshape(width, width), axis=1)
    for start in (1, 5, 7):
        z, _ = predicted_small(POWER, start, 54-start**2, INDEX, mod)
        projection[int(normalized_class(z, POWER, width))] ^= 1
    a, b = source_pair(SOURCE, mod)
    z = (ROW[0]*a+ROW[1]*b)*pow(DEN, -1, mod)%mod
    assert int(normalized_class(a, POWER, width)) == 292
    assert int(normalized_class(z, POWER, width)) == 180
    assert projection.sum() == 250 and projection[292] == 1 and projection[180] == 0

    f = 21
    shift = (POWER-f)//2
    end = isqrt(2*3**f)//2*2
    j = np.arange(-end, end+1, 2, dtype=np.int64)
    passed = screen(f, shift, j, 4_000_000)
    groups = normalized_class(1+pow(3, shift, mod)*j, POWER, width)
    counts = np.bincount(groups[passed], minlength=width)
    assert (counts.min(), counts.max(), counts.sum()) == (19, 53, 16531)
    assert counts[180] == 32 and counts[292] == 40
    assert projection@counts == 8045
    print("Folded cells, totals, min, max, odd-cell survivors", width,
          counts.sum(), counts.min(), counts.max(), projection@counts)


def leading(value, base, size):
    top = (value/(arb(base)**(size-MATCH))).floor().unique_fmpz()
    assert top is not None and fmpz(base)**(MATCH-1) <= top < fmpz(base)**MATCH
    return top


def high_parts(value):
    return leading(value, 2, 332_196_494), leading(value, 10, 100_001_109)


def near_candidates():
    ctx.prec = 6_650_200
    unit = acb(5, arb(29).sqrt())/arb(54).sqrt()
    powered = unit**INDEX
    alpha = (ROW[0]*powered.real+ROW[1]*powered.imag/arb(29).sqrt())/DEN
    radius = (2*arb(3)**BASE).sqrt()
    floor = (radius*alpha).floor().unique_fmpz()
    assert floor is not None and 0 < alpha < 1
    stride = fmpz(10)**MATCH
    a, b = source_pair(SOURCE, stride)
    z = (ROW[0]*a+ROW[1]*b)*pow(fmpz(DEN), -1, stride)%stride
    wanted = (z-1)*pow(fmpz(3), -SHIFT, stride)%stride
    first = floor+(wanted-floor)%stride
    assert first%2 == 0 and first > floor
    assert first.bit_length() == 6_648_917
    assert (1+pow(fmpz(3), SHIFT, stride)*first)%stride == z
    assert (2*pow(fmpz(3), POWER, stride)-z*z)%5
    assert int(normalized_class(int(z%2048), POWER, 512)) == 180

    ctx.prec = 3_322_200
    total = 2*arb(3)**POWER
    reference = high_parts(total*(1-alpha*alpha))
    for k in (0, WIDTH-1):
        j = first+stride*k
        beta = (arb(j)+arb(3)**-SHIFT)/radius
        assert 0 < beta < 1
        assert high_parts(total*(1-beta*beta)) == reference
    assert 2*SHIFT+BASE == POWER and SHIFT >= BASE+2
    ctx.prec = 128
    print("Both ends checked, decimal digits and bits per end", MATCH)
    return first, stride


def screen_neighbors(first, stride):
    primes = list(small_primes(4_000_000))[3:]
    residues = remainder_tree(primes, first)
    mask = np.ones(WIDTH, dtype=bool)
    for q, jr in zip(primes, residues.tolist()):
        if q%24 not in (1, 5, 19, 23):
            continue
        root = int(fmpz(6).sqrtmod(q))*pow(3, (BASE-1)//2, q)%q
        offset = pow(3, -SHIFT, q)+jr
        inverse = pow(10, -MATCH, q)
        for signed in (root, -root):
            start = (signed-offset)*inverse%q
            mask[start::q] = False
    digest = sha256(np.packbits(mask, bitorder="little")).hexdigest()
    assert digest == "0de13ab3d2fcf0a264fe993ae95ad91b8d8959edf7a66cd47fd6fbc6d72c9d17"
    assert mask.sum() == 200599 and np.flatnonzero(mask)[0] == 2

    pending = np.flatnonzero(mask)
    for q in SPLIT:
        y = pow(3, SHIFT, q)
        jm = (int(first%q)+int(stride%q)*(pending%q))%q
        n = (2*pow(3, POWER, q)-(1+y*jm)**2)%q
        allowed = np.array([noncube(x, q) for x in range(q)])
        primary(q)
        pending = pending[~allowed[n]]
        if len(pending) == 0:
            break
    assert q == 109 and len(pending) == 0
    print("Near candidates, survivors, last witness", WIDTH, mask.sum(), q)

    wheel = fmpz.primorial_ui(4_000_000)
    y = pow(fmpz(3), SHIFT, wheel)
    total = 2*pow(fmpz(3), POWER, wheel)
    for k in (0, 2):
        n = (total-(1+y*(first+stride*k))**2)%wheel
        common = n.gcd(wheel)
        assert common == (43*3673*186773 if k == 0 else 1)
        if k == 2:
            assert noncube(n, 7) and primary(7)[2] == -13
        print("Independent k, primorial gcd", k, common)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    small_checks()
    exclusions()
    cell_check()
    screen_neighbors(*near_candidates())
    print("Total CPU seconds", round(process_time()-start, 3))
