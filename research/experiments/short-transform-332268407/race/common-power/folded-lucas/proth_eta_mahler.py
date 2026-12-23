"""Check finite differences on a central block of odd trial divisors."""

from math import gcd

from proth_eta import COUNT, EXPONENT, MASK
from proth_eta_histogram import MODULI
from proth_eta_triples import SHORT


def exponents(r, s):
    """Check the size comparisons in bit exponents, even at prize width."""
    m = 4*r - 1
    d = r + s                  # D = 2^d
    a = 2*d - 2                # A = 2^a
    t = 4*s - 2                # T = 2^t
    assert m+t == 2*a+1 and 2*d == a+2
    assert 3 <= d < a < m-2
    residual = m-2*d           # R = W / D^2
    assert d < residual <= 2*d-2
    common = min(a-1, m-a+1)   # G = gcd(A/2, W/(A/2))
    assert common >= 3 and 2*common <= m
    assert 2*common-2 >= a+5
    return m, d, a, t


def coefficient(support, k):
    """Newton coefficient mod 2, using Lucas' rule for odd binomials."""
    return sum((j & k) == j for j in support) & 1


def degree(support, length):
    return next(k for k in reversed(range(length)) if coefficient(support, k))


def shifted(W, A, D, T, witness):
    """Check the sparse subsequence of coefficients after shifting the interval."""
    step = D//2
    length = A//2
    ordered = {}
    oriented = {}
    for j in range(0, length, step):
        x = 2*A-D+1+2*j
        y = pow(x, -1, W)
        h = (x*y-1)//W
        if h < 3*T and h % 3 == 2:
            ordered[j] = (h-2)//3
            if x < y:
                oriented[j] = (h-2)//3
    assert ordered == {0: witness, D: witness}
    assert oriented == {0: witness}
    for k in range(length//step):
        assert coefficient(ordered, k*step) == int((k & 2) == 0)
        assert coefficient(oriented, k*step) == 1
    return length//step


def small(r, s):
    m, d, a, t = exponents(r, s)
    W, D, A, T = 1 << m, 1 << d, 1 << a, 1 << t
    length = A//2
    witness = (2*T-2)//3
    ordered = {}
    for j in range(length):
        x = A+1+2*j
        y = pow(x, -1, W)
        h = (x*y-1)//W
        if h < 3*T and h % 3 == 2:
            ordered[j] = ((h-2)//3, y)

    # Independent check of the floor difference at every trial and label.
    direct = {}
    for label in range(T):
        n = 1+W*(2+3*label)
        for j in range(length):
            x = A+1+2*j
            if n//x != (n-1)//x:
                assert j not in direct
                direct[j] = (label, n//x)
    assert direct == ordered
    planted = {j: hit for j, hit in ordered.items() if j % (D//2) == 0}
    assert planted == {length-D//2: (witness, 2*A+D+1)}

    oriented = {j: label for j, (label, y) in ordered.items() if A+1+2*j < y}
    assert all((j ^ (length//2)) not in oriented for j in oriented)
    for stop in {T, (55*T+63)//64}:
        assert witness < stop
        for support in (ordered, oriented):
            labels = {j for j in support if ordered[j][0] < stop}
            assert coefficient(labels, length-D//2) == 1
            for q in MODULI:
                row = {j for j in labels if ordered[j][0] % q == witness % q}
                assert coefficient(row, length-D//2) == 1

    clean_cases = 0
    for label in set(oriented.values()):
        support = {j for j in oriented if oriented[j] == label}
        actual = degree(support, length)
        assert actual >= length//2
        if gcd(1+W*(2+3*label), 3*5*7) == 1:
            step = length//8
            assert len({j % step for j in support}) == len(support)
            assert actual >= length-step
            clean_cases += 1
    terms = shifted(W, A, D, T, witness)
    print("m, floor checks, ordered, oriented, clean labels, shifted terms",
          m, T*length, len(ordered), len(oriented), clean_cases, terms)
    return clean_cases


def prize():
    m, d, a, t = exponents((EXPONENT+1)//4, 7)
    assert m == EXPONENT and 1 << t == COUNT and SHORT*64 == 55*COUNT
    witness = (2*COUNT-2)//3
    assert 2+3*witness == 2*COUNT and witness < SHORT
    assert (1+pow(2, m+t+1, 25)) % 25 == 10
    with MASK.open("rb") as trial:
        trial.seek(witness//8)
        assert trial.read(1)[0] & (1 << (witness % 8)) == 0
    stored = [q for q in MODULI if witness % q != q-1]
    assert len(stored) == 10
    print("Witness, prefix length, stored rows", witness, SHORT, stored)
    print("Known-input coefficient", f"2^{a-1} - 2^{d-1}")
    print("Shifted nonzero coefficients, oriented and ordered", f"2^{a-d}", f"2^{a-d-1}")
    print("Nonempty oriented block, fixed clean label", f"2^{a-1} - 2^{a-32}")
    print("Nonempty oriented block, arbitrary subset", f"2^{a-2}")


if __name__ == "__main__":
    clean = sum(small(r, s) for r, s in [(5, 1), (6, 1), (7, 1), (8, 2)])
    assert clean > 0
    prize()
