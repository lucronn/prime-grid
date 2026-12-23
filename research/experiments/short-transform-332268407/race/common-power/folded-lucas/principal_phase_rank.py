"""Check lower bounds for binary subsequences of Mersenne binomial sums."""

from math import isqrt

from flint import fmpz, nmod_mat


def intersection_bound(p, a, b, c, q_min):
    assert 1 <= a*c <= p and a-1+p*(c-1) < q_min
    variables = a*b*c
    d = (isqrt((2*a-1)**2+8*(variables-1))-(2*a-1))//2
    equations = a*d+d*(d-1)//2
    assert 0 < d < q_min and equations < variables <= equations+a+d
    degree = a-1+p*(b+c-2)
    return degree//d, d, variables, equations, degree


def target(p, a, b, c):
    assert fmpz(p).is_prime()
    # Every prime factor q of M is 1 mod 2p. This only checks a short initial range.
    for k in range(1, 500):
        assert pow(2, p, 2*k*p+1) != 1
    bound, d, variables, equations, degree = intersection_bound(p, a, b, c, 2*500*p+1)
    rank = p-(bound+1)//2
    bytes_used = (p*rank+7)//8
    print(p, "D", d, "unknowns", variables, "equations", equations, "degree", degree,
          "N <=", bound, "rank >=", rank, "fraction", rank/(p-1),
          "bytes", bytes_used, "seconds", bytes_used/320e9)


def check_hankel(p, q):
    """Generate coefficients via Pascal updates, independently of the roots argument."""
    group = {pow(2, j, q) for j in range(p)}
    assert len(group) == p and q % 8 == 7
    count = sum((1-h) % q in group for h in group)
    assert count == sum((h-1) % q in group for h in group)
    assert 2*count <= p-1 and count % 2 == 1
    if q == 2**p-1:
        assert count == 1
    coeff = [1]+[0]*(p-1)
    history = [coeff]
    for _ in range(16*p+8):
        coeff = [(coeff[i]-coeff[i-1]) % q for i in range(p)]
        history.append(coeff)
    checks = 0
    for multiplier in (1, 2, 4, 8):
        for offset in range(multiplier):
            for ell in (0, 1, p//2):
                terms = [history[multiplier*n+offset][ell] for n in range(1, 2*p)]
                hankel = nmod_mat([terms[j:j+p] for j in range(p)], q)
                expected = p-(count+1)//2
                if multiplier == 1:
                    expected = p-1
                elif ell == 0 and offset % 2:
                    expected = p-count
                assert hankel.rank() == expected, (p, q, multiplier, offset, ell)
                checks += 1
    return checks


if __name__ == "__main__":
    checks = 0
    pairs = 0
    for p in range(5, 62, 2):
        if fmpz(p).is_prime():
            for q, _ in fmpz(2**p-1).factor():
                if q % 8 == 7:
                    checks += check_hankel(p, int(q))
                    pairs += 1
    print(pairs, "prime-field controls,", checks, "Hankel ranks")
    target(332268407, 381041, 1744, 872)
    target(337223773, 384958, 1753, 876)
