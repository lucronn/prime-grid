"""Product, sum and single-branch tests in the binary cyclotomic tower."""
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz, fq_default_ctx, nmod_mat

from grid_parallel_sqcross import S, thresholds
from grid_parallel_sqjoint import halves
from grid_parallel_sqmodes import combine, valuation


def quartic_index(a, i, p):
    return next(j for j in range(4) if pow(i, j, p) == a)


def tower(p, s):
    """Build a residue field and list Frobenius orbits of oriented embeddings."""
    d = 1 << s
    m = d//4
    degree = 1
    while pow(p, degree, d) != 1:
        degree *= 2
    field = fq_default_ctx(p, degree, "z")
    exponent = (p**degree-1)//d
    for shift in range(1, p+1):
        z = (field.gen()+field(shift))**exponent
        if z**(d//2) == -field.one():
            break
    else:
        raise ValueError("No primitive root in the tested shifts")
    eta = field(5)**exponent
    unoriented = set(range(1, d, 4))
    indices = []
    while unoriented:
        g = min(unoriented)
        image = z**g
        j = next(j for j in range(d) if image**j == eta)
        indices.append(j)
        for _ in range(degree):
            assert (z**g)**j == eta
            unoriented.remove(g)
            g = g*p % d
    assert len(indices)*degree == m
    assert z**sum(indices) == (field(5)**((p-1)//4)).inverse()
    marked = p % d == 1 and pow(5, (p-1)//2, p) == p-1
    branch = sum(j in (1, d-1) for j in indices)
    signed = sum((0, 1, 0, -1)[j % 4] for j in indices)
    assert branch == marked and abs(signed) == m*marked
    return degree, len(indices), marked


def extensions():
    cases = branches = split = marked = 0
    for p in (13, 37, 73, 97, 193, 241, 577, 769, 1153):
        assert p % 12 == 1 and fmpz(p).is_prime()
        for s in range(3, 7):
            degree, count, hit = tower(p, s)
            cases += 1
            branches += count
            split += degree == 1
            marked += hit
    print("Finite fields, branches, split, selected", cases, branches, split, marked)


def compressed(p, s, i):
    """Sum the same cosets using only integers with O(log p + s) bits."""
    d = 1 << s
    h = min(s, valuation(p-1, 2))
    f = 1 << (s-h)
    count = 1 << (h-2)
    reduced = pow(p, f, d*(p-1))
    assert reduced % d == 1
    eta = pow(5, (reduced-1)//d, p)
    assert pow(eta, 1 << h, p) == 1
    product_value = pow(eta, count*(2*count-1), p)
    assert product_value*pow(5, (p-1)//4, p) % p == 1
    product_index = quartic_index(product_value, i, p)
    quartic = quartic_index(pow(eta, d//4, p), i, p)
    return product_index, count*(0, 1, 0, -1)[quartic]


def actual():
    groups = halves(33)
    row = groups[2]+groups[3]
    s = thresholds(row)[0]
    assert s == 78
    m = 1 << (s-2)
    matches = 0
    for item in row:
        if item.a < s:
            continue
        u = 3**item.r << item.v
        i = 6*u*u
        n = 1+i*i
        assert n == item.n and i % 5 == 4 and i % (1 << (s//2)) == 0
        factors = {int(p): e for p, e in item.n.factor()}
        assert prod(p**e for p, e in factors.items()) == n
        total = index = 0
        for p, e in factors.items():
            local, signed = compressed(p, s, i % p)
            total += e*signed
            index += e*local
        assert total % m == 0 and index % 4 == 1
        counts = combine(factors)
        parity = sum(c for length, c in counts.items() if length % (1 << s) == 0) % 2
        assert total//m % 2 == parity == int(item.n.is_prime())
        matches += 1
        if item.r in (2, 4):
            assert min(factors) > 32_000_000 and gcd(2*item.r+1, 2*item.v+1) == 1
            print("H=33, r, v, product index, signed/m, cycle parity",
                  item.r, item.v, index % 4, total//m, parity)
    print("Eligible H=33 labels", matches)


def rank_checks():
    # Frobenius multiplication on (1+4Z mod 2^s) x {1,-1}.
    for s in range(3, 10):
        d, m = 1 << s, 1 << (s-2)
        group = [(a, e) for a in range(1, d, 4) for e in (1, -1)]
        rank_test = nmod_mat(2*m, 2*m, 2)
        for row, (a, e) in enumerate(group):
            for column, (b, f) in enumerate(group):
                rank_test[row, column] = int(a*b % d == 1 and e*f == -1)
        assert rank_test.rank() == 2*m
        # A primitive m-th root in a finite field permits exact Fourier checks.
        prime = 1+m
        while not fmpz(prime).is_prime():
            prime += m
        generator = next(g for g in range(2, prime)
                         if pow(g, (prime-1)//2, prime) == prime-1)
        root = pow(generator, (prime-1)//m, prime)
        for j in range(m):
            total = sum(pow(root, j*k, prime) for k in range(m)) % prime
            assert total == m*int(j == 0)
    print("Verified ranks from 4 through", 2*m, "target log2 rank", S-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    extensions()
    actual()
    rank_checks()
    print("CPU seconds", round(process_time()-start, 4))
