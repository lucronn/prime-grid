"""Rank and exact reconstruction on a single low-bit class in characteristic two."""

from math import isqrt

from gfn_theta_tower import trace_support


LIMIT = (1 << 18) + 1


def columns(count):
    """Store [z^(1+8n)] Delta^(1+8j) in bit n, one j per integer."""
    bound = (LIMIT - 1)//8
    triangular = [i*(i+1)//2 for i in range(isqrt(2*bound)+1)]
    value = sum(1 << t for t in triangular if t <= bound)
    mask = (1 << (bound+1))-1
    steps = [1+8*t for t in triangular if 1+8*t <= bound]
    result = []
    for _ in range(count):
        result.append(value)
        product = 0
        for step in steps:
            product ^= value << step
        value = product & mask
    return result


def slice_bits(value, stride, start=0):
    """Keep coefficients in a specified class of the compressed index."""
    length = (LIMIT-1)//8+1
    coefficients = f"{value:0{length}b}"[::-1]
    return int(coefficients[start::stride][::-1], 2)


def elimination(vectors, allowed):
    """Pivot on earliest row. Keep the combinations for an independent solve."""
    basis = {}
    for column, value in enumerate(vectors):
        value &= allowed
        combination = 1 << column
        while value:
            pivot = (value & -value).bit_length()-1
            if pivot not in basis:
                basis[pivot] = (value, combination)
                break
            old, selector = basis[pivot]
            value ^= old
            combination ^= selector
    return basis


def solve(basis, target):
    combination = 0
    while target:
        pivot = (target & -target).bit_length()-1
        vector, selector = basis[pivot]
        combination ^= selector
        target ^= vector
    return combination


def divisors(n, r):
    half = 1 << (r+1)
    wanted = 1 if (n-1) & (2*half) else 1+half
    bit = 0
    for d in range(1, isqrt(n-1)+1):
        if n % d == 0:
            bit ^= d % (2*half) == wanted or (-d) % (2*half) == wanted
    return bit


def predicted(r):
    selector = 1 << (1 << (2*r-1))
    for s in range(1, r+1):
        offset = 1 << (s+r+1)
        for lower in trace_support(s-1, 1 << (r-s+1)):
            selector ^= 1 << ((offset+lower-1)//8)
    return selector


def multiply(x, y, mask):
    if x.bit_count() > y.bit_count():
        x, y = y, x
    result = 0
    while x:
        lowest = x & -x
        result ^= y << (lowest.bit_length()-1)
        x ^= lowest
    return result & mask


def power(degree, limit):
    """Use the Frobenius map to construct an odd-square power in z."""
    result = 1
    mask = (1 << (limit+1))-1
    while degree:
        step = degree & -degree
        squares = sum(1 << (step*k*k) for k in range(1, isqrt(limit//step)+1, 2))
        result = multiply(result, squares, mask)
        degree ^= step
    return result


def check_norms():
    tests = 0
    for r in range(2, 5):
        g = 1 << (r-1)
        height = (4**r-1)//3
        for selector in [*range(1, 32), 1 << 8, predicted(r)]:
            degree = 1+8*(selector.bit_length()-1)
            top = g*(degree+height-1)
            limit = top+128
            mask = (1 << (limit+1))-1
            series = 0
            for j in range(selector.bit_length()):
                if selector >> j & 1:
                    series ^= power(1+8*j, limit)
            norm = 1
            for start in range(1, 8*g, 8):
                positions = sum(1 << i for i in range(start, limit+1, 8*g))
                norm = multiply(norm, series & positions, mask)
            highest = 0
            while norm:
                highest = (norm & -norm).bit_length()-1
                assert highest <= top
                norm ^= power(highest, limit)
            assert highest == top
            tests += 1
    print("Exact norm degrees checked", tests)


def check():
    raw = columns(513)
    for r in range(2, 6):
        count = 1+(1 << (2*r-1))
        target = predicted(r)
        assert target.bit_length() == count
        for level in (r, r+1):
            step = 1 << (level+2)
            stride = step//8
            size = (LIMIT-1)//step+1
            all_rows = (1 << size)-1
            vectors = [slice_bits(x, stride) for x in raw[:count]]
            assert not any(x >> size for x in vectors)
            full = elimination(vectors, all_rows)
            assert len(full) == count
            cutoff = max(full)+1
            assert len(elimination(vectors, (1 << (cutoff-1))-1)) == count-1
            first = 1+(cutoff-1)*step
            degree = 1+8*(count-1)
            height = (4**level-1)//3
            g = 1 << (level-1)
            bound = g*(degree+height-1)-(g-1)*(4*g+1)
            assert first <= bound
            truth = sum(divisors(n, r) << i for i, n in enumerate(range(1, LIMIT+1, step)))
            training_rows = 3*size//4 if cutoff <= 3*size//4 else size
            fit = (1 << training_rows)-1
            recovered = solve(elimination(vectors, fit), truth & fit)
            assert recovered == target
            evaluation = 0
            for j, vector in enumerate(vectors):
                if recovered >> j & 1:
                    evaluation ^= vector
            assert evaluation == truth and truth
            restricted = elimination(vectors, all_rows ^ truth)
            assert len(restricted) < count
            print("level, modulus, columns, last pivot, bound, high rows, terms, marks, rank loss",
                  r, step, count, first, bound, size-training_rows, target.bit_count(),
                  truth.bit_count(), count-len(restricted))

        stride = 1 << (r-1)
        adjacent = [slice_bits(x, stride, 1) for x in raw[:count]]
        assert len(elimination(adjacent, (1 << len(range(9, LIMIT+1, stride*8)))-1)) == count

    # Independent small products in the full z coordinate, including off-class zeros.
    odds = [j*j for j in range(1, 65, 2)]
    mask = (1 << 4097)-1
    p = 1
    for degree in range(1, 67):
        next_value = 0
        for shift in odds:
            next_value ^= p << shift
        p = next_value & mask
        if degree % 8 == 1:
            assert not any(p >> i & 1 for i in range(3, 4097, 8))
            small = sum(((p >> j) & 1) << i for i, j in enumerate(range(1, 4097, 8)))
            assert small == raw[degree//8] & ((1 << 512)-1)
        if degree % 8 == 2:
            assert not any(p >> i & 1 for i in range(1, 4097, 8))
    print("Four neighboring classes, nine direct columns and both zero controls verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    check()
    check_norms()
