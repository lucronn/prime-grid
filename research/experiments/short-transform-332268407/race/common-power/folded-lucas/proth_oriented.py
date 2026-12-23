"""Verify oriented determinant norms and extraction of primitive dyadic roots."""

from collections import Counter
from itertools import permutations
from math import prod

from flint import nmod_poly


def valuation_cells(p, q, numerator, denominator):
    """Use only the two formal determinant coefficient lists, indexed by z degree."""
    x = nmod_poly([0, 1], p)
    phi = x ** (q // 2) + 1
    cells = [phi]
    for b in range(1, q, 2):
        substitution = x.pow_mod(b, phi)
        for coefficients in (numerator, denominator):
            remaining = phi
            pieces = []
            for coefficient in coefficients:
                common = remaining.gcd(coefficient.compose_mod(substitution, phi))
                piece = remaining // common
                if piece.degree() > 0:
                    pieces.append(piece)
                remaining = common
                if remaining.degree() == 0:
                    break
            assert remaining.degree() == 0
            refined = [cell.gcd(piece) for cell in cells for piece in pieces]
            cells = [cell for cell in refined if cell.degree() > 0]
        if len(cells) == q // 2:
            break
    assert prod(cells) == phi
    return cells


def extract(p, q, w, cells):
    """Recover a primitive 2w-th root from a formal partition."""
    if q <= w:
        return None
    x = nmod_poly([0, 1], p)
    power = x ** (q // (2 * w))
    for cell in cells:
        value = power % cell
        if value.degree() == 0:
            root = int(value[0])
            assert pow(root, w, p) == p - 1
            return root
    return None


def check_profile(p, q, r, selected, counts):
    x = nmod_poly([0, 1], p)
    one = nmod_poly([1], p)
    constant = prod((x - pow(r, a, p) for a in selected), start=one)
    cells = valuation_cells(p, q, [constant, one], [one])
    weight = sum(pow(a, -1, q) for a in selected) % q
    counts["profiles"] += 1
    for h in range(1, q.bit_length() - 1):
        w = 1 << h
        root = extract(p, q, w, cells)
        counts["depth_checks"] += 1
        if w * weight % q:
            assert root is not None
            counts["required_roots"] += 1
        if root is not None:
            counts["extracted_roots"] += 1
    return cells, weight


def profiles(p, q, r, counts):
    """Exercise every zero/one valuation pattern without giving r to the extractor."""
    for mask in range(1 << (q // 2)):
        selected = [a for a in range(1, q, 2) if mask >> (a // 2) & 1]
        cells, weight = check_profile(p, q, r, selected, counts)
        if q == 16 and selected == [1, 3]:
            # Each initial cell contains both orientations modulo 4.
            assert weight == 12 and extract(p, q, 2, cells) is not None


def mixed_profiles(p, q, r, counts):
    """Select three residue classes modulo a smaller order, including all lifts."""
    for exponent in range(4, q.bit_length()):
        order = 1 << exponent
        selected = [a for a in range(1, q, 2) if a % order in (1, 3, 5)]
        cells, weight = check_profile(p, q, r, selected, counts)
        assert len(cells) == order // 2
        assert all(cell.degree() == q // order for cell in cells)
        assert weight * (order // 2) % q == q // 2
        assert extract(p, q, order // 2, cells) is not None
        assert extract(p, q, order, cells) is None


def determinant(p, q, modulus, j_value, coefficients):
    """Pack X^a z^b as t^(a*stride+b), with no carry between z and X degrees."""
    d = modulus.degree()
    stride = d * (len(coefficients) - 1) + 1
    t = nmod_poly([0, 1], p)
    one = nmod_poly([1], p)
    matrix = [[nmod_poly([], p) for col in range(d)] for row in range(d)]
    # E = (2/q) sum X^a J^(-a) for 0 <= a < q/2, using J^(q/2) = -1.
    for a in range(q // 2):
        project = j_value.pow_mod((-a) % q, modulus) * pow(q // 2, -1, p)
        for b, coefficient in enumerate(coefficients):
            column = project * (coefficient - (b == 0)) % modulus
            if a == b == 0:
                column += one
            monomial = t ** (a * stride + b)
            for col in range(d):
                for row in range(d):
                    matrix[row][col] += monomial * column[row]
                column = t * column % modulus
    value = nmod_poly([], p)
    for perm in permutations(range(d)):
        inversions = sum(a > b for i, a in enumerate(perm) for b in perm[i + 1:])
        value += (-1) ** inversions * prod(matrix[i][a] for i, a in enumerate(perm))
    value %= t ** (stride * (q // 2)) + 1
    return [nmod_poly([int(value[a * stride + b]) for a in range(q // 2)], p)
            for b in range(stride)]


def norm_checks(p, q, r, counts):
    """Compare the formal determinant with direct powers in each residue field."""
    y = nmod_poly([0, 1], p)
    nonresidue = next(i for i in range(2, p) if pow(i, (p - 1) // 2, p) == p - 1)
    factors = [(y - 1, 2, 1), (y - 2, 1, 3), (y**2 - nonresidue, 1, q - 1)]
    modulus = prod(factor**e for factor, e, a in factors)
    j_value = nmod_poly([], p)
    for factor, e, a in factors:
        other = modulus // (factor**e)
        gcd, inverse, _ = other.xgcd(factor**e)
        assert gcd == 1
        j_value += inverse * other * pow(r, a, p)
    assert j_value.pow_mod(q // 2, modulus) == p - 1
    one = nmod_poly([1], p)
    powers = {pow(r, a, p): a for a in range(q)}
    local_powers = [[j_value.pow_mod(j, factor) for j in range(q)] for factor, e, a in factors]
    for f, g in [([y + 3, one], [y + 5, 2 * one]),
                 ([y - 2, one], [y**2 - nonresidue, 2 * one])]:
        numerator = determinant(p, q, modulus, j_value, f)
        denominator = determinant(p, q, modulus, j_value, g)
        cells = valuation_cells(p, q, numerator, denominator)
        weights = Counter()
        for factor, e, a in factors:
            weights[a] += e * factor.degree() * ((f[0] % factor == 0) - (g[0] % factor == 0))
        weight = sum(v * pow(a, -1, q) for a, v in weights.items())
        for h in range(1, q.bit_length() - 1):
            w = 1 << h
            root = extract(p, q, w, cells)
            assert w * weight % q == 0 or root is not None
        for z in range(p):
            local = 0
            norms = {a: [1, 1] for a in range(1, q, 2)}
            for (factor, e, a), basis in zip(factors, local_powers):
                size = p ** factor.degree()
                for index, coefficients in enumerate((f, g)):
                    value = (coefficients[0] + z * coefficients[1]) % factor
                    norm = value.pow_mod((size - 1) // (p - 1), factor)
                    assert norm.degree() <= 0
                    norms[a][index] = norms[a][index] * int(norm[0]) ** e % p
                    if value != 0:
                        symbol = value.pow_mod((size - 1) // q, factor)
                        assert symbol.degree() == 0
                        local += (-1) ** index * e * basis.index(symbol)
            formal = 1
            for a, pair in norms.items():
                for index, coefficients in enumerate((numerator, denominator)):
                    value = sum(int(c(pow(r, a, p))) * z**i for i, c in enumerate(coefficients)) % p
                    assert value == pair[index]
                    counts["determinant_values"] += 1
                    formal = formal * pow(value, (-1) ** index * pow(a, -1, q) % q, p) % p
            if formal:
                assert powers[pow(formal, (p - 1) // q, p)] == local % q
                counts["symbol_products"] += 1
            else:
                counts["exceptional_labels"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    counts = Counter()
    for p in (17, 97):
        for q in (4, 8, 16):
            r = next(i for i in range(2, p) if pow(i, q // 2, p) == p - 1)
            profiles(p, q, r, counts)
            norm_checks(p, q, r, counts)
    higher = Counter()
    for q in (32, 64, 128, 256):
        p = 257
        r = next(i for i in range(2, p) if pow(i, q // 2, p) == p - 1)
        mixed_profiles(p, q, r, higher)
        if q == 256:
            norm_checks(p, q, r, higher)
    queries = 20_000_000
    excluded = 2 * 128 * queries * 256 * 256
    assert 332_192_752 // 2 - 8 * queries - excluded.bit_length() - 1 == 6_096_326
    print("orders 4 to 16", dict(counts))
    print("orders 32 to 256", dict(higher))
