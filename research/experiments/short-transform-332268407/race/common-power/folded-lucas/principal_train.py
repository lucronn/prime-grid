"""Binary matrix products for dyadic relative-norm primality certificates.

In a train, the two matrices at level i read digit i, least significant first.
All contractions and rank tests use exact arithmetic.
"""
from math import gcd, isqrt
from time import process_time

from flint import fmpq_mat, fmpz, fmpz_mod_ctx, fmpz_mod_mat, fmpz_poly

from principal_flat import M, T, X, check, factors


def compress(values):
    """Exact two-way rank factorizations, used only on the small producers."""
    length = len(values)
    assert length >= 2 and length & (length-1) == 0
    if not any(values):
        zero = fmpq_mat([[0]])
        return [(zero, zero)]*(length.bit_length()-1)
    rows = [values]
    train = []
    while length > 2:
        size = len(rows)
        pair = [row[b::2] for b in range(2) for row in rows]
        reduced, rank = fmpq_mat(pair).rref()
        rows = reduced.tolist()[:rank]
        pivots = [next(i for i, c in enumerate(row) if c) for row in rows]
        coords = [[row[i] for i in pivots] for row in pair]
        train.append((fmpq_mat(coords[:size]), fmpq_mat(coords[size:])))
        length //= 2
    train.append(tuple(fmpq_mat([[row[b]] for row in rows]) for b in range(2)))
    return train


def coefficient(train, index):
    value = fmpq_mat([[1]])
    for k, matrices in enumerate(train):
        value = value*matrices[(index >> k) & 1]
    return value[0, 0]


def transitions(state, pair, digit, negative):
    """Coefficient convolution using two carries and optional second-input sign."""
    size = pair[0].nrows()
    width = pair[0].ncols()
    out = [fmpq_mat(width, width), fmpq_mat(width, width)]
    for carry in (0, 1):
        i = carry*size*size
        matrix = fmpq_mat(size, size, state[i:i+size*size])
        for a in (0, 1):
            b = (digit-a-carry) % 2
            target = (a+b+carry)//2
            term = pair[a].transpose()*matrix*pair[b]
            if negative and b:
                out[target] -= term
            else:
                out[target] += term
    return out[0].entries()+out[1].entries()


def norm_identity(n, a, q):
    """Check A(X)A(-X) = n Q(X)^2 in Q[X]/(X^D+1), assuming valid train shapes."""
    assert len(a) == len(q)
    states = [[1, 0, -n, 0]]
    peak = 1
    for k, (left, right) in enumerate(zip(a, q)):
        cut = 2*left[0].nrows()**2
        both = []
        for state in states:
            for digit in (0, 1):
                first = transitions(state[:cut], left, digit, k == 0)
                second = transitions(state[cut:], right, digit, False)
                both.append(first+second)
        # Preserve only independent states for the processed prefixes.
        basis, rank = fmpq_mat(both).rref()
        states = basis.tolist()[:rank]
        if not states:
            return True, peak
        peak = max(peak, rank)
    # A final carry contributes a minus sign from X^D = -1.
    return all(x-y+u-v == 0 for x, y, u, v in states), peak


def verify(n, a, q, nonzero):
    """The supplied index certifies Q is nonzero."""
    d = 1 << len(a)
    if not (d >= 4 and 1 < n < d**3//2 and (n-1) % (d*d) == 0):
        return False
    if isqrt(n)**2 == n or not (0 <= nonzero < d) or not coefficient(q, nonzero):
        return False
    return norm_identity(n, a, q)[0]


def make_sum(n, d):
    """Try a cyclic character sum without a prime label or a logarithm table."""
    powers = [(n-1)//q for q in factors(n-1)]
    g = next((a for a in range(2, 64) if gcd(a, n) == 1 and
              all(pow(a, k, n) != 1 for k in powers)), None)
    if g is None:
        return None, None
    modulus = fmpz(n)
    coeffs = [0]*d
    x = 1
    for j in range(n-1):
        sign = -1 if j & d else 1
        coeffs[j % d] += sign*fmpz(1-x).jacobi(modulus)
        x = (x*g) % n
    return coeffs, g


def modular_rank(a, u, p):
    return fmpz_mod_mat([a[i::u] for i in range(u)], fmpz_mod_ctx(p)).rank()


def det_bound(u, v, r):
    return r > u//2 or v*(u//2-r+1) <= r*(u-r)


def check_interval(a, p, g):
    """Verify the actual zero half, ranks and both bounds at all cuts."""
    d = len(a)
    root = pow(g, (p-1)//(2*d), p)
    for j in range(1, 2*d, 2):
        x = pow(root, j, p)
        value = 0
        for c in reversed(a):
            value = (value*x+c) % p
        assert (value == 0) == (j < d)
    for bits in range(1, d.bit_length()-1):
        u = 1 << bits
        v = d//u
        r = modular_rank(a, u, p)
        assert det_bound(u, v, r)
        assert u <= 2**(r-1) or v <= r*2**(r-1)


def euler(n):
    a = next(i for i in range(2, n) if fmpz(i).jacobi(n) != 1)
    return pow(a, (n-1)//2, n) == n-1


def scaled():
    totals = dict(produce=0, compress=0, verify=0, euler=0)
    for d in (8, 16, 32, 64):
        positives = 0
        peaks = []
        widths = []
        q = compress([1]+[0]*(d-1))
        for h in range(1, d//2):
            n = 1+h*d*d
            start = process_time()
            a, g = make_sum(n, d)
            after_sum = process_time()
            assert a is not None  # The bounded seed search succeeded on this sample.
            train = compress(a)
            after_train = process_time()
            passed, peak = norm_identity(n, train, q)
            after_check = process_time()
            simple = euler(n)
            last = process_time()
            totals["produce"] += after_sum-start
            totals["compress"] += after_train-after_sum
            totals["verify"] += after_check-after_train
            totals["euler"] += last-after_check
            direct = (fmpz_poly(a)*fmpz_poly([c*(-1)**i for i, c in enumerate(a)])) % (X**d+1)
            assert passed == (direct == n) == simple == bool(fmpz(n).is_prime())
            assert [coefficient(train, i) for i in range(d)] == a
            if passed:
                positives += 1
                check_interval(a, n, g)
                widths.append(max(pair[0].ncols() for pair in train))
                peaks.append(peak)
        print("D", d, "found", positives, "of", d//2-1,
              "maximum digit ranks", widths, "span peaks", peaks)
    print("CPU", totals)


def controls():
    # A nonconstant correction and a nonsymmetric one. Q need not be a scalar.
    a, _ = make_sum(257, 16)
    for b in ([3, 0, 1], [0, 0, 2, 0, -1], [1, 0, -1, 0, 4, 0, 5]):
        q = b+[0]*(16-len(b))
        p = (fmpz_poly(a)*fmpz_poly(q)) % (X**16+1)
        values = [int(p[i]) for i in range(16)]
        train = compress(values)
        right = compress(q)
        index = next(i for i, c in enumerate(q) if c)
        assert verify(257, train, right, index)
        assert not verify(257, train, right, 1)
        values[7] += 1
        assert not verify(257, compress(values), right, index)
    # A mixed flat certificate which meets a rank-two cut.
    special = [-1, 2, -2, 0, 0, 0, 0, 0, 0, 0, -8, -8, -4, 8, -6, 2]
    assert check(257, special)
    assert [pair[0].ncols() for pair in compress(special)] == [2, 2, 2, 1]


def target():
    assert T % 2 == 0 and M+30 == 3*T-1
    s = T//2
    assert s < 2**26
    # r <= s-26 implies r 2^(r-1) < 2^s.
    print("Jacobi balanced rank exceeds 2^", s-2, "relative norm rank at least", s-25)
    n = T-26
    states = n*n//4
    assert (n//2)**2 == states
    print("total ranks lower bound", states)
    assert 6*(M+30) < 2**31
    print("mixed flat balanced rank at least", (s-59)//2+1,
          "total lower bound", (T-60)**2//8)


if __name__ == "__main__":
    target()
    controls()
    scaled()
