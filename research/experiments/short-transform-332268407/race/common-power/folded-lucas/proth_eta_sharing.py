"""Check limits on sharing certified short relations across dyadic seeds."""

from collections import defaultdict
from math import comb
from random import Random
from statistics import median
from time import process_time

from flint import fmpz_mat

from proth_eta_columns import factor_pairs
from proth_eta_quarter import Block, COUNT, EXPONENT, J, Y, short_relation, v2


def quantiles(points, count, r):
    ordered = sorted(points, key=lambda x: format(x, f"0{r}b")[::-1])
    return [ordered[i*len(ordered)//count] for i in range(count)]


def interpolation_checks():
    rng = Random(628)
    lifted = 0
    for _ in range(500):
        r = rng.randrange(2, 9)
        points = rng.sample(range(1, 1 << r, 2), rng.randint(1, 1 << (r-1)))
        q = r-(len(points).bit_length()-1)
        degree = rng.randint(1, 20)
        if len(points) <= degree:
            lifted += 1
        while len(points) <= degree:
            points += [x+(1 << r) for x in points]
            r += 1
        sample = quantiles(points, degree+1, r)
        for x in sample:
            cost = sum(v2(x-y) for y in sample if x != y)
            assert cost <= (q+1)*degree-degree.bit_count()
    print("Quantile sets", 500, "including lifted sets", lifted)


def local_distances():
    # Compare the valuation of f_x-f_y with that of its linear coefficient.
    rng = Random(2030)
    for _ in range(500):
        r = rng.randint(4, 24)
        b = 1 << r
        x, y = rng.sample(range(1, b, 2), 2)
        z, w = pow(x, -1, b), pow(y, -1, b)
        k, h = (x*z-1)//b, (y*w-1)//b
        numerator = (k*y-h*x, b*(k-h)+z*y-w*x, b*(z-w))
        valuation = min(v2(c) for c in numerator if c)
        assert valuation <= v2(x*x-y*y) <= r+1
        if x+y != b:
            u = x if x % 4 == 1 else b-x
            v = y if y % 4 == 1 else b-y
            assert v2(x*x-y*y) == 1+v2(u-v)


def primitive(poly):
    result = poly.primitive()[1]
    return result if result.leading_coefficient() > 0 else -result


def project(poly, degree, num, den):
    return sum(c*J**int(i)*num**int(j)*den**(degree-int(j))
               for (i, j), c in poly.terms())


def basis(block, d, transport):
    """Construct the unscaled basis directly or by the original saturation."""
    exponents = [(i, j) for i in range(d+1) for j in range(d+1)]
    rows = []
    for e in range(d+1):
        factor = block.modulus**e * block.f**(d-e)
        if transport:
            num, den = block.k+block.x*Y, block.z+block.b*Y
            boundary = [num**i*den**(e-i) for i in range(e+1)]
        else:
            num = Y
            boundary = [Y**i for i in range(e+1)]
        boundary.extend(J**i*num**e for i in range(1, e+1))
        for term in boundary:
            coeffs = (factor*term).to_dict()
            rows.append([coeffs.get(key, 0) for key in exponents])
    if transport:
        return fmpz_mat(rows)
    for i in range(len(exponents)):
        row = [0]*len(exponents)
        row[i] = block.modulus**d
        rows.append(row)
    return fmpz_mat(fmpz_mat(rows).hnf().tolist()[:len(exponents)])


def basis_check():
    signatures = set()
    for x in range(1, 1 << 7, 2):
        block = Block(17, 2, 7, x, 2)
        old = basis(block, 2, False)
        new = basis(block, 2, True)
        assert new.hnf() == old
        signatures.add(tuple(old.entries()))
    assert len(signatures) == 64
    print("Matching bases and distinct HNFs", len(signatures))

    v = 70 << 65
    block = Block(259, COUNT, 103, (2*v*v-2*v+1) % (1 << 103), 1 << 40)
    for d in (2, 4):
        assert basis(block, d, True).hnf() == basis(block, d, False)
        scales = [block.width**i*block.height**j for i in range(d+1) for j in range(d+1)]
        for transport in (False, True):
            setup, reduced = [], []
            for _ in range(3):
                start = process_time()
                matrix = basis(block, d, transport)
                setup.append(process_time()-start)
                scaled = fmpz_mat([[c*s for c, s in zip(row, scales, strict=True)]
                                   for row in matrix.tolist()])
                vector = scaled.lll().tolist()[0]
                reduced.append(process_time()-start)
                assert sum(abs(c) for c in vector) < block.modulus**d
            print("Degree", d, "transport", transport, "microseconds setup, through LLL",
                  round(median(setup)*1e6), round(median(reduced)*1e6))


def global_poly(block, local):
    degree = int(local.total_degree())
    terms = ((int(i), int(j), c) for (i, j), c in local.terms())
    return primitive(sum(c*(J-block.x)**i*(Y-block.z)**j*block.b**(degree-i-j)
                         for i, j, c in terms))


def global_check(poly, block, k):
    """Form Q_u and its full translated coefficient vector independently."""
    terms = [(int(i), int(j), int(c)) for (i, j), c in poly.terms()]
    left, right = map(int, poly.degrees())
    norm = sum(abs(c) << (2*k*(i+j)) for i, j, c in terms)
    for u in range(right+1):
        coeffs = [0]*(left+right+1)
        for i, j, c in terms:
            coeffs[right+i-j] += c*comb(j, u)
        odd = [i for i, c in enumerate(coeffs) if c % 2]
        if odd:
            break
    span = odd[-1]-odd[0]
    translated = []
    for i in range(len(coeffs)):
        coefficient = sum(comb(j, i)*coeffs[j]*block.x**(j-i)
                          for j in range(i, len(coeffs)))
        translated.append(coefficient << (block.r*i))
    valuation = min(v2(c) for c in translated if c)
    assert (1 << (u*block.m+k*span)) <= norm < 1 << (u*block.m+valuation)
    assert 0 < span and k*span < valuation <= block.r*span
    for index in (-2, 0, 1, 3):
        value = sum(c*index**i for i, c in enumerate(translated))
        assert value % (1 << (k*span+1)) == 0


def complete():
    # A slightly wider toy product window makes every seed geometrically live.
    m, r, size, start, k = 21, 10, 2, 2, 6
    assert ((start+1) << r)**2 < 1+((3*size-1) << m)
    local_groups = defaultdict(list)
    global_groups = defaultdict(list)
    source_groups = defaultdict(list)
    for x in range(1, 1 << r, 2):
        block = Block(m, size, r, x, start)
        local = primitive(short_relation(block, 2))
        assert block.norm(local) < 1 << block.valuation(local)
        global_relation = global_poly(block, local)
        global_check(global_relation, block, k)
        source = project(local, 2, block.z*Y-block.k, block.x-block.b*Y)
        assert project(source, 2, block.k+x*Y, block.z+block.b*Y) == local
        source_groups[str(primitive(source))].append(x)
        local_groups[str(local)].append(x)
        global_groups[str(global_relation)].append(x)
    assert max(map(len, global_groups.values())) < 1 << (r-k+1)
    assert max(map(len, source_groups.values())) <= 2
    for description, groups in (("global", global_groups), ("local", local_groups),
                                ("transported", source_groups)):
        print("Toy", description, "distinct", len(groups),
              "largest sharing group", max(map(len, groups.values())))


def shared_lines():
    # W*L = (3/2)*2^(2n), n=15. This gives J=4S and Y=3S.
    m, r, size, start, k = 28, 13, 2, 4, 8
    b = 1 << r
    for sign in (1, -1):
        accepted = []
        step = 1 << (k+1)
        for x in range(sign % step, b, step):
            block = Block(m, size, r, x, start)
            constant, rem = divmod(x+block.z-2*sign, b)
            assert rem == 0 and 0 <= constant <= 2
            line = J+Y+constant
            assert block.norm(line) < 1 << block.valuation(line)
            assert global_poly(block, line) == J+Y-2*sign
            global_check(J+Y-2*sign, block, k)
            accepted.append(x)
        assert len(accepted) == 1 << (r-k-1)
        print("Shared line sign", sign, "empty seeds", len(accepted))


def parity_check():
    m, size, r, start = 25, 256, 11, 64
    first = Block(m, size, r, 213, start)
    second = Block(m, size, r, 629, start)
    assert all(c % 32 == 0 for c in (first.f-second.f).coeffs())
    assert all(c % 32 == 0 for c in (basis(first, 2, True)-basis(second, 2, True)).entries())
    pairs = [(a, t) for a, t in factor_pairs(m, size) if start <= a >> r < 2*start]
    assert pairs == [(137429, 212)] and pairs[0][0] % first.b == first.x
    for x in range(1, first.b//2, 2):
        z = pow(x, -1, first.b)
        k = (x*z-1)//first.b
        assert (first.b-x-z+k) % 2 == k % 2
    print("Equal low five basis bits, distinct seed outputs, total pairs", len(pairs))


def prize():
    n, rem = divmod(EXPONENT+COUNT.bit_length(), 2)
    assert not rem and n == 166_096_417
    k = (n+1)//2
    assert 2*k == n+1
    print("Global distinct exponent, strict", k-2)
    for d in (1, 2, 8, 128, 1024, 12885):
        rank = (d+1)**2
        numerator = (2*d*((d+2)*EXPONENT+3*(d+1)*32)
                     +3*(d+1)*(rank-1+4*d.bit_length()))
        r = numerator//(2*d*(4*d+5))+1
        local_bits = n-r+1
        assert k+1 <= r <= n-2
        assert r-local_bits+3 >= (2*d).bit_length()
        print("Degree", d, "seed bits", r, "local distinct exponent, strict",
              local_bits-4, "shared empty exponent per sign", r-k-1)


if __name__ == "__main__":
    start_time = process_time()
    interpolation_checks()
    local_distances()
    basis_check()
    complete()
    shared_lines()
    parity_check()
    prize()
    print("CPU seconds", round(process_time()-start_time, 3))
