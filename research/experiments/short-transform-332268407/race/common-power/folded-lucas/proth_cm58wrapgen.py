"""Sparse 2-adic sections of the cyclic trace, by rational coefficient extraction."""

from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx

from proth_cm58wrapfirst import M, Q, cyclic, universal


RING = fmpz_mod_poly_ctx(Q)
X = RING.gen()


def order_weight(d):
    return int(fmpz(d).euler_phi()-fmpz(d).moebius_mu())


def bivariate_controls():
    """Build the rational series in n and k, then compare with literal cyclic products."""
    cap = 96
    limit = 16
    rows = [RING([0]) for _ in range(cap+1)]
    for d in range(2, limit+1):
        step = 1-X**d
        current = RING([1])
        for n in range(d, cap+1, d):
            current = (current*step).truncate(limit+1)
            rows[n] += order_weight(d)*(1-current)
    count = 0
    for n in range(2, cap+1):
        total = 0
        for k, value in enumerate(cyclic(n, min(limit, n-1))):
            total = (total+int(rows[n][k])) % Q
            assert total == n*value % Q
            count += 1
    print("Bivariate coefficients checked", count)


def root_series(d, length):
    """Unique constant-one solution of A^d = 1-X, through degree length."""
    root = RING([1])
    precision = 1
    while precision <= length:
        precision = min(length+1, 2*precision)
        power = root.pow_trunc(d-1, precision)
        inverse = power.inverse_series_trunc(precision)*pow(d, -1, Q)
        root = (root-(root*power-1+X)*inverse).truncate(precision)
    assert root.pow_trunc(d, length+1) == 1-X
    return root


def generating_function(weights):
    """Construct P(Z)/D(Z) before choosing any candidate multiplier."""
    limit = max(weights)
    assert M >= 128+limit.bit_length()-1
    terms = []
    for d in range(3, limit+1, 2):
        shift = -pow(pow(2, M, d), -1, d) % d
        root = root_series(d, limit//d)
        prefix = [0]
        for t in range(1, limit//d+1):
            prefix.append((prefix[-1]-int(root[t])) % Q)
        value = sum(c*prefix[k//d] for k, c in weights.items())*order_weight(d)
        terms.append(((value % Q)*X**shift, 1-X**d))
    while len(terms) > 1:
        pairs = []
        for j in range(1, len(terms), 2):
            a, b = terms[j-1]
            c, d = terms[j]
            pairs.append((a*d+b*c, b*d))
        if len(terms) % 2:
            pairs.append(terms[-1])
        terms = pairs
    numerator, denominator = terms[0]
    assert denominator.degree() == limit**2//4-1
    assert denominator*denominator(-X) == denominator.inflate(2)
    return numerator, denominator


def extract(numerator, reflected, index):
    """Only the bits of the multiplier enter the query."""
    while index:
        product = numerator*reflected
        numerator = RING(product.coeffs()[index % 2::2])
        index //= 2
    return int(numerator[0])


def sparse_controls():
    weights = {4: 1, 8: 3, 16: 9, 32: 27, 64: 81}
    numerator, denominator = generating_function(weights)
    reflected = denominator(-X)
    checks = 0
    nonzero = 0
    for i in (0, 4, 5, 9, 10, 15, 10_988_687, 52_993_582, 58_853_637, 2**26-1):
        a = 29*(3073+6*i)**2
        answer = extract(numerator, reflected, a)
        # Independent low-cutoff check, using direct modular division tests.
        reference = 0
        for d in range(3, max(weights)+1, 2):
            if (1+a*pow(2, M, d)) % d == 0:
                reference += sum(c*universal(k, d) for k, c in weights.items())
        assert answer == reference % Q
        checks += 1
        nonzero += bool(answer)
    assert nonzero == 5
    print("Prize multipliers, nonzero, denominator degree", checks, nonzero,
          denominator.degree())


def period_controls():
    binary = fmpz_mod_poly_ctx(2)
    for k in (8, 16, 32, 64, 128):
        p, q = generating_function({k//2: 3, k: 1})
        p = binary([int(c) % 2 for c in p.coeffs()])
        q = binary([int(c) % 2 for c in q.coeffs()])
        degree = q.degree()-q.gcd(p).degree()
        bound = sum(int(fmpz(d).euler_phi()) for d in range(k//2+1, k, 2)
                    if fmpz(d).moebius_mu())
        assert bound <= degree
        print("k, forced degree, reduced degree", k, bound, degree)


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    bivariate_controls()
    sparse_controls()
    period_controls()
    print("CPU seconds", process_time()-start_time)
