"""Two polynomial eliminations for arbitrary nonzero rational shifts."""

from collections import defaultdict

from flint import fmpz_mpoly_ctx, fmpz_poly

from proth_diffusion_digitcertificate import T, locations

ALPHA = fmpz_poly([0, 1])
RING = fmpz_mpoly_ctx.get(("t", "alpha"))
Y, PARAMETER = RING.gens()


def system(w):
    cancel, _ = locations(w)
    current = {(0, 0): fmpz_poly([1])}
    following = {(0, 1): fmpz_poly([1])}
    keys = []
    columns = []
    for b in range(w+1):
        for h in range(w, -1, -3):
            for a in range(3):
                shift = h-b-2*a
                if shift < 0 or shift % 2:
                    continue
                i = shift//2
                keys.append((i, a, b))
                columns.append([current.get((j-i, m-2*a), fmpz_poly()) for j, m in cancel])
        new = defaultdict(fmpz_poly)
        for (j, m), value in current.items():
            new[j, m+2] += ALPHA*value
            new[j-1, m+4] -= 2*value
            new[j-2, m+6] += value
            new[j-2, m] -= value
        for (j, m), value in following.items():
            new[j-1, m] -= 2*value
            new[j-2, m+2] += 4*value
        current = following
        following = {key: value for key, value in new.items() if value}
    assert len(keys) == len(cancel)+2
    return keys, [list(row) for row in zip(*columns)]


def relations(matrix):
    """Fraction-free elimination with two free columns. Check both outputs separately."""
    rows = len(matrix)
    order = list(range(rows+2))
    denominator = fmpz_poly([1])
    for k in range(rows):
        _, row, column = min((value.degree(), i, j) for i in range(k, rows)
                             for j, value in enumerate(matrix[i]) if j >= k and value)
        matrix[k], matrix[row] = matrix[row], matrix[k]
        order[k], order[column] = order[column], order[k]
        for line in matrix:
            line[k], line[column] = line[column], line[k]
        pivot = matrix[k][k]
        for i, line in enumerate(matrix):
            if i == k:
                continue
            multiplier = line[k]
            for j in range(k+1, rows+2):
                if line[j] or (multiplier and matrix[k][j]):
                    line[j] = (line[j]*pivot-multiplier*matrix[k][j])//denominator
        denominator = pivot
    for j in (rows, rows+1):
        coefficients = [fmpz_poly() for _ in order]
        coefficients[order[j]] = denominator
        for i, line in enumerate(matrix):
            coefficients[order[i]] = -line[j]
        common = denominator
        for value in coefficients:
            common = common.gcd(value)
        yield [value//common for value in coefficients]


def certificate(w):
    keys, matrix = system(w)
    polynomials = []
    degree = norm_bits = 0
    for vector in relations([row[:] for row in matrix]):
        assert all(not sum(a*b for a, b in zip(row, vector, strict=True) if a and b)
                   for row in matrix)
        degree = max(degree, max(p.degree() for p in vector))
        norm = int(sum(sum(map(abs, p)) for p in vector))
        norm_bits = max(norm_bits, norm.bit_length())
        poly = RING.constant(0)
        for value, (i, a, b) in zip(vector, keys, strict=True):
            assert (w+i-2*a-4*b) % 3 == 0
            if i == 0 and value:
                coefficient = sum(v*PARAMETER**j for j, v in enumerate(value))
                poly += coefficient*4**(w-b)*Y**((w+a-b)//3)*(1-Y)**b
        polynomials.append(poly)
    resultant = polynomials[0].resultant(polynomials[1], 0)
    assert resultant and resultant.degrees()[0] == 0
    coeffs = resultant.to_dict()
    out = fmpz_poly([coeffs.get((0, j), 0) for j in range(1+resultant.degrees()[1])])
    print("w, parameter degree, norm bits, resultant degree", w, degree, norm_bits, out.degree())
    return out, degree, norm_bits


def bound(w, z, degree, norm_bits):
    _, remainder = locations(w)
    height = norm_bits+(34+6*z)*degree+(6*z+4)*w
    determinant_bits = 2*w*(height+2*w)
    assert determinant_bits < T
    overhead = height+(z+5)*w+2*w*z+1
    limit = min((-j*T-overhead)//m for j, m in remainder if m)-z-2
    assert 2*limit+16 < T and z+2 < T
    assert max(j*T+m*(limit+z+2)+overhead for j, m in remainder) <= 0
    return limit, determinant_bits


def universal(first, second, shifts):
    left, d, h = certificate(first)
    right, e, k = certificate(second)
    common = left.gcd(right)
    exceptional = 3*ALPHA+1
    power = common.degree()
    assert power > 0 and common == common[0]*exceptional**power
    print("Only common root -1/3, multiplicity", power)
    for z in shifts:
        x, bits = bound(first, z, d, h)
        y, more = bound(second, z, e, k)
        print("Shift bits, offset bits, max resultant bits", z, min(x, y), max(bits, more))


if __name__ == "__main__":
    universal(8, 10, (8192, 16384))
    universal(18, 20, (16, 512, 2048, 4096))
