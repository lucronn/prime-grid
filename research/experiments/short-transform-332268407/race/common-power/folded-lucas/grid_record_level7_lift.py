"""All-precision construction for signed level-seven parities, replayed to W^64."""
from functools import cache
from itertools import product
from time import process_time

from flint import ctx

from grid_igusa_witt import BITS, LIMIT, artin_hasse, bits, multiply, splitting
from grid_record_level7 import DEGREE, reader
from proth_diffusion_orbit_trace import negative_log_quarter, unit_root


def binary_product(left, right):
    """Ordinary binary polynomials in the Tate parameter, without truncation."""
    if left.bit_count() > right.bit_count():
        left, right = right, left
    result = 0
    for i in bits(left):
        result ^= right << i
    return result


@cache
def binary_power(base, n):
    if n == 0:
        return 1
    half = binary_power(base, n//2)
    square = binary_product(half, half)
    return binary_product(square, base) if n & 1 else square


A = 0b111
F = binary_product(binary_power(0b110, 7), 0b1011)
G = binary_power(A, 12)
J = (1 << 3) ^ (1 << 5)
TWIST = binary_product(J, binary_power(A, 9))
# F4[t] uses two bits per coefficient. The masks suffice for degree < 8192.
WIDTH = 16384
EVEN_BITS = ((1 << WIDTH)-1)//3
SECTION_MASKS = [((1 << WIDTH)-1)//((1 << (1 << i))+1) for i in range(1, 14)]


def scale(poly, scalar):
    """F4 acts by 0, 1, omega, omega² in that order, with omega²=1+omega."""
    if scalar == 0:
        return 0
    if scalar == 1:
        return poly
    low, high = poly & EVEN_BITS, (poly >> 1) & EVEN_BITS
    if scalar == 2:
        return high ^ ((high ^ low) << 1)
    return (low ^ high) ^ (low << 1)


def times_binary(poly, binary):
    """F4[t] times F2[t], keeping the two-bit encoding."""
    result = 0
    for i in bits(binary):
        result ^= poly << (2*i)
    assert result.bit_length() <= WIDTH
    return result


def section(poly):
    """Keep coefficients at even indices and halve their indices."""
    poly &= SECTION_MASKS[0]
    for j, mask in enumerate(SECTION_MASKS[1:], 1):
        poly = (poly | (poly >> (1 << j))) & mask
        if poly.bit_length() <= 2 << j:
            break
    return poly


def constant_step(numerator, pole):
    """Apply U_4(F G² ·) to numerator/A^pole."""
    next_pole = max(0, (pole-24+3)//4)
    factor = binary_product(F, binary_power(A, 24+4*next_pole-pole))
    return section(section(times_binary(numerator, factor))), next_pole


def check_constant_step():
    pivots = {}
    for i in range(1, 25):
        v = 1 << (2*i)
        for _ in range(2):
            v = constant_step(v, 0)[0]
        image = v
        for _ in range(3):
            image = constant_step(image, 0)[0]
        assert image == v
        while v and v.bit_length() in pivots:
            v ^= pivots[v.bit_length()]
        if v:
            pivots[v.bit_length()] = v
    assert len(pivots) == 3


@cache
def eigenvector(root):
    """Project the first usable polynomial basis vector to this simple unit."""
    inverse = (0, 1, 3, 2)[root]
    for j in range(1, 25):
        term = 1 << (2*j)
        result = 0
        for k in range(1, 5):
            term = scale(constant_step(term, 0)[0], inverse)
            if k >= 2:
                result ^= term
        if result:
            assert constant_step(result, 0)[0] == scale(result, root)
            return result
    raise AssertionError("Missing unit eigenvector")


def solve(rhs, pole, root):
    """Solve (B0+root)x + c*v0 = rhs, with rational entries over A^pole."""
    inverse = (0, 1, 3, 2)[root]
    term = scale(rhs, inverse)
    current = pole
    result = 0
    # Geometric sum until the residual is a polynomial.
    while current:
        result ^= times_binary(term, binary_power(A, pole-current))
        value, current = constant_step(term, current)
        term = scale(value, inverse)
    # On polynomials the operator T=B0/root obeys T^5=T².
    powers = [term]
    for _ in range(4):
        powers.append(scale(constant_step(powers[-1], 0)[0], inverse))
    result ^= times_binary(term ^ powers[1] ^ powers[3], binary_power(A, pole))
    projection = scale(powers[2] ^ powers[3] ^ powers[4], root)
    vector = eigenvector(root)
    coefficient = next(j for j in range(4) if scale(vector, j) == projection)
    return result, coefficient


def source_terms():
    """Coefficient of W^m in the Igusa splitting function over A^(12m)."""
    coefficients = splitting(artin_hasse())
    numerators = {}
    for m in range(LIMIT):
        value = 0
        for j in range(m+1):
            if (coefficients[j] >> m) & 1:
                value ^= binary_product(binary_power(F, j), binary_power(G, m-j))
        numerators[m, 0] = value
        numerators[m, 1] = binary_product(value, TWIST)
    return numerators


def branch(source, root):
    """Lift the eigenvalue of B + rho*A_even, with an epsilon twist marker."""
    vector, forward, eigen = {}, {}, {}

    def known(table, n, e, r, base):
        # The term with no source weight is treated in the linear solve.
        value = 0
        for j in range(n+1):
            for a in range(e+1):
                if j or a:
                    value ^= times_binary(table[n-j, e-a, r], source[j, a])
        stepped = section(times_binary(value, base))
        return times_binary(stepped, binary_power(A, 6*(n+e)))

    for index in product(range(LIMIT), range(2), range(2)):
        n, e, r = index
        pole = 12*(n+e)
        if index == (0, 0, 0):
            vector[index] = eigenvector(root)
            eigen[index] = root
            forward[index] = section(times_binary(vector[index], F))
            continue
        half = known(vector, n, e, r, F)
        rhs = known(forward, n, e, r, G)
        rhs ^= times_binary(section(times_binary(half, G)), binary_power(A, pole//2))
        if r:
            rhs ^= forward[n, e, 0]
        for (j, k, l), scalar in eigen.items():
            if not scalar or (j, k, l) == (0, 0, 0) or j > n or k > e or l > r:
                continue
            term = scale(vector[n-j, e-k, r-l], scalar)
            rhs ^= times_binary(term, binary_power(A, 12*(j+k)))
        vector[index], eigen[index] = solve(rhs, pole, root)
        direct = section(times_binary(vector[index], F))
        forward[index] = half ^ times_binary(direct, binary_power(A, pole//2))
    return {(e, r): [eigen[n, e, r] for n in range(LIMIT)]
            for e, r in product(range(2), repeat=2)}


def raised(series, exponent):
    result = 1
    while exponent:
        if exponent & 1:
            result = multiply(result, series)
        exponent >>= 1
        if exponent:
            series = multiply(series, series)
    return result


def binary_part(values, scalar):
    assert all(v in (0, scalar) for v in values)
    return sum(int(v == scalar) << i for i, v in enumerate(values))


def parameters():
    source = source_terms()
    fixed = branch(source, 1)
    other = branch(source, 2)
    log = negative_log_quarter(unit_root(-1, 2, BITS), BITS)
    e = raised(artin_hasse(), log)
    assert log == 25
    assert binary_part(fixed[0, 0], 1) == multiply(e, e)
    assert binary_part(fixed[0, 1], 1) == binary_part(fixed[1, 1], 1) == e
    assert not any(fixed[1, 0]) and not any(other[1, 0])
    u = binary_part(other[0, 0], 2)
    c = binary_part(other[0, 1], 3)
    v = binary_part(other[1, 1], 3)
    assert (u, c, v) == (0xb09fad16f59a3a3f, 0xa0054106a0334472, 0xf89cf58cc7dba8ab)
    assert all(u & 15 != raised(artin_hasse(), i) & 15 for i in range(4))
    assert u & 3 == 3 and c & 3 == 2 and v & 1
    return e, u, c, v


@cache
def masks(precision):
    """Read a cell by [W^(precision-1)] (tau/W) E^(-ell) times its series."""
    result = []
    h = precision.bit_length()-1
    tau_over_w = sum(1 << ((1 << j)-1) for j in range(h+1))
    for i in range(precision):
        ell = negative_log_quarter(4*i+1, h)
        shift = raised(artin_hasse(), -ell % precision)
        value = multiply(tau_over_w, shift)
        result.append(sum(((value >> j) & 1) << (precision-1-j) for j in range(precision)))
    return result


def table(degree, precision, params):
    e, u, c, v = params
    assert degree >= 4*precision+5 and degree % 2 and degree % 3
    main = raised(u, degree//2)
    plus = multiply(main, c ^ v)
    minus = raised(e, degree) ^ multiply(main, v)
    return tuple([((series & mask).bit_count() & 1) for mask in masks(precision)]
                 for series in (plus, minus))


def checks(params):
    independent = reader()
    for d in range(49, 97, 2):
        if d % 3:
            assert table(d, 8, params) == independent(d)
    for h in range(1, BITS+1):
        p = 1 << h
        for start in (265, 269):
            rows = [table(start+6*i, p, params) for i in range(p)]
            assert rows[0] == table(start+6*p, p, params)
            for j in range(p):
                assert all(sum(pair[side][j] for pair in rows) % 2 for side in (0, 1))
                if p >= 4:
                    assert sum(a[j] ^ b[j] for a, b in rows[::2]) % 2
    print("Independent level-seven tables and recurrence checks through precision", LIMIT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    check_constant_step()
    params = parameters()
    print("Binary series E1, U, C, V", *(hex(s) for s in params))
    checks(params)
    full = table(DEGREE, LIMIT, params)
    for sign, row in zip((1, -1), full):
        print("Class mod 7, parity string, odd cells", 5*sign % 7, "".join(map(str, row)), sum(row))
    print("CPU seconds", round(process_time()-started, 3))
