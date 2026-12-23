"""Exact binary sections of the square-sign polynomial and its cyclic projector."""

from array import array
from itertools import combinations
import json
from math import comb, isqrt
import sys
from time import perf_counter

from cyclic_sign import HERE, cyclic, rotate


def poly_divmod(a, b):
    """Polynomial arithmetic on bit strings over F_2."""
    quotient = 0
    while a.bit_length() >= b.bit_length():
        shift = a.bit_length()-b.bit_length()
        quotient |= 1 << shift
        a ^= b << shift
    return quotient, a


def projector_check(n):
    decision, projector, signal = cyclic(n)
    modulus = (1 << n)+1
    a, b = modulus, projector
    while b:
        a, b = b, poly_divmod(a, b)[1]
    primitive, rem = poly_divmod(modulus, a)
    assert rem == 0 and primitive > 1
    assert poly_divmod(projector, primitive)[1] == 1
    assert poly_divmod(signal, a)[1] == 0
    value = 2
    for j in range(2, n//2+1):
        value ^= rotate(value, 16*j, n, modulus-2)
    assert value & 1 == decision and poly_divmod(value, a)[1] == 0

    # Compute the period by squaring X modulo the whole primitive component.
    residue = 2
    for degree in range(1, n):
        square = sum(1 << (2*i) for i in range(residue.bit_length()) if residue >> i & 1)
        residue = poly_divmod(square, primitive)[1]
        assert (residue == 2) == (pow(2, degree, n) == 1)
        if residue == 2:
            break
    assert residue == 2 and (primitive.bit_length()-1) % degree == 0
    m = ((n+1) & -(n+1)).bit_length()-1
    k = (n+1) >> m
    if k > 1:
        bits = k.bit_length()
        assert degree >= m*((m+bits-1)//bits+1)
    return k > 1


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            pos = row.bit_length()
            if pos not in basis:
                basis[pos] = row
                break
            row ^= basis[pos]
    return len(basis)


def sections(p, width):
    """Require both parity values on common square columns of each tested subset."""
    assert (p+1) % width == 0
    columns = (p+1)//width-1
    _, _, signal = cyclic(p)
    known = [0]*width
    labels = [0]*width
    for t in range(p//2+1):
        z = t*t % p
        j, i = divmod(z, width)
        bit = int(t % 4 in (1, 2))
        assert (signal >> z) & 1 == bit
        if j < columns:
            known[i] |= 1 << j
            labels[i] |= bit << j
    for i, row in enumerate(labels):
        assert row == sum(((signal >> (i+width*j)) & 1) << j for j in range(columns))
    tested = passed = 0
    depth = 0
    for size in range(1, width+1):
        complete = True
        for subset in combinations(range(width), size):
            mask = (1 << columns)-1
            parity = 0
            for i in subset:
                mask &= known[i]
                parity ^= labels[i]
            both = bool(mask & parity and mask & ~parity)
            complete &= both
            tested += 1
            passed += both
        if not complete:
            break
        depth = size
    actual = rank(labels)
    balls = sum(comb(width, j) for j in range(depth//2+1))
    assert 1 << actual >= balls
    return dict(p=p, rows=width, columns=columns, tested=tested, both_witnesses=passed,
                guaranteed_through=depth, packing_rank_min=(balls-1).bit_length(),
                actual_signal_rank=actual)


def tent_control():
    """Integer weighted sums on a grid large enough for the analytic inequalities."""
    p, width, depth = 442367, 4, 2
    assert p == (27 << 14)-1 and all(p % i for i in range(2, isqrt(p)+1))
    assert p > (4*width*depth*4**depth)**2
    h, c = (p+1)//4, p//2
    length = (p+1)//(2*width)
    signed = array("q", [0])*p
    for u in range(c+1):
        t = 4*u % p
        z = t*t % p
        pos = 2*max(h-u, 0)
        neg = max(h-(c-u), 0)+max(h-(c+1-u), 0)
        assert not (pos and neg)
        assert (pos-neg < 0) == (t % 4 in (1, 2))
        assert signed[z] == 0
        signed[z] = (pos-neg)*(2 if u else 1)
    assert sum(signed) == 0 and sum(map(abs, signed)) == 4*h*h
    results = []
    for size in range(1, depth+1):
        for rows in combinations(range(width), size):
            absolute = contrast = 0
            for j in range(2*length-1):
                term = length-abs(j-length+1)
                for i in rows:
                    term *= signed[width*j+i]
                absolute += abs(term)
                contrast += term
            # Compare each weighted sum against its own Fourier main term.
            scale = length*(2*h)**size
            error = size*(1 << size)*scale
            main = length**2*(4*h*h)**size
            assert (absolute*p**size-main)**2 <= (error*p**size)**2*p
            assert contrast**2 <= error**2*p
            assert abs(contrast) < absolute
            results.append(dict(rows=list(rows), total=absolute, signed=contrast))
    return dict(p=p, width=width, subsets=results)


def benchmark():
    sieve = json.loads((HERE/"sieve.json").read_bytes())
    m = sieve["m"]
    low = sieve["k0"]
    high = low+(sieve["count"]-1)*sieve["stride"]
    assert m == 332192808 and (1 << 30) < low <= high < (1 << 31)
    degree = m*((m+30)//31+1)
    bits, depth = 83_000_000, 41_500_000
    assert bits < m and depth % 2 == 0
    # sqrt(p) > 4 D depth 4^depth for D=2^bits.
    gap = (m+30)//2-(2+bits+depth.bit_length()+2*depth)
    assert gap > 0
    radius = depth//2
    rank_floor = radius*(bits-radius.bit_length())
    return dict(width=m+31, section_bits=bits, parity_depth=depth,
                exponent_margin_bits=gap, packing_radius=radius,
                binary_rank_strict_lower=rank_floor,
                dense_vector_bytes_min=rank_floor//8+1,
                trace_matrix_width_min=isqrt(rank_floor)+1,
                primitive_degree_min=degree, primitive_bytes_min=(degree+7)//8)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record only for the initial calculation")
    start = perf_counter()
    checks = [projector_check(n) for n in range(7, 512, 8) if n % 3]
    grids = [sections(p, 16) for p in (1279, 5119, 13567)]
    result = dict(projectors=len(checks), order_bounds=sum(checks), grids=grids,
                  tents=tent_control(), benchmark=benchmark())
    elapsed = perf_counter()-start
    file = HERE/"section_rank.json"
    if sys.argv[1:]:
        with file.open("x") as out:
            json.dump(dict(result=result, seconds=elapsed), out, indent=2)
            out.write("\n")
    assert json.loads(file.read_bytes())["result"] == result
    print(result["benchmark"], grids, elapsed)


if __name__ == "__main__":
    main()
