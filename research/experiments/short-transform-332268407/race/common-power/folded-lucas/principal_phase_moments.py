"""Check the power moments independently against local characters at each divisor."""

from math import comb, isqrt, prod


# Other listed parents are checked by Lucas-Lehmer.
FACTORS = {
    11: (23, 89),
    23: (47, 178481),
    29: (233, 1103, 2089),
    37: (223, 616318177),
    41: (13367, 164511353),
    43: (431, 9719, 2099863),
    47: (2351, 4513, 13264529),
}


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n)+1))


def local_table(p):
    parent = (1 << p)-1
    if p in FACTORS:
        divisors = FACTORS[p]
        assert prod(divisors) == parent and all(map(prime, divisors))
    else:
        x = 4
        for _ in range(p-2):
            x = (x*x-2) % parent
        assert x == 0
        divisors = (parent,)
    phases = [0]*p
    for ell in divisors:
        logs = {pow(2, k, ell): k for k in range(p)}
        assert len(logs) == p and (ell-1) % p == 0
        for d in range(1, p):
            symbol = pow((1 << d)-1, (ell-1)//p, ell)
            phases[d] = (phases[d]+logs[symbol]) % p
    return phases


def constants(p):
    # Bernoulli and ordered Bell numbers need only the first p-1 entries.
    bernoulli, ordered = [1], [1]
    for k in range(1, p-1):
        total = sum(comb(k+1, j)*bernoulli[j] for j in range(k))
        bernoulli.append(-total*pow(k+1, -1, p) % p)
        ordered.append(sum(comb(k, j)*ordered[j] for j in range(k)) % p)
    return bernoulli, ordered


def rank(p, phase):
    matrix = [[phase[s*pow(t, -1, p) % p] for t in range(1, p)] for s in range(1, p)]
    count = 0
    for col in range(p-1):
        pivot = next((r for r in range(count, p-1) if matrix[r][col]), None)
        if pivot is None:
            continue
        matrix[count], matrix[pivot] = matrix[pivot], matrix[count]
        inverse = pow(matrix[count][col], -1, p)
        for r in range(count+1, p-1):
            scale = matrix[r][col]*inverse % p
            matrix[r] = [(x-scale*y) % p for x, y in zip(matrix[r], matrix[count])]
        count += 1
    return count


def verify(p):
    full = range(1, p)
    half = range(1, (p+1)//2)
    q = [0]+[(pow(i, p-1, p*p)-1)//p for i in full]
    weights = [0]+[pow(2, 1-i, p) for i in full]
    phase = local_table(p)
    bernoulli, ordered = constants(p)
    moments = [sum(phase[d]*pow(d, k, p) for d in full) % p for k in range(p-1)]
    assert moments[0] == -sum(weights[i]*q[i] for i in full) % p
    for k in range(1, p-1):
        a = p-1-k
        left = sum(weights[i]*pow(i, k, p) for i in full) % p
        right = sum(q[j]*pow(j, a, p) for j in full) % p
        assert left == 2*ordered[k] % p
        assert right == -bernoulli[a]*pow(a, -1, p) % p
        assert moments[k] == -left*right % p
    for d in full:
        inv = pow(d, -1, p)
        plain = sum(weights[i]*(q[i]-q[i*inv % p]) for i in full)
        paired = sum((weights[i]+weights[p-i])*(q[i]-q[i*inv % p])
                     + weights[p-i]*(1-d)*pow(i, -1, p) for i in half)
        restored = -sum(value*pow(inv, k, p) for k, value in enumerate(moments))
        assert phase[d] == plain % p == paired % p == restored % p
        assert phase[p-d] == (phase[d]-2*d*q[2]) % p
    if p in (11, 31, 37):
        actual = rank(p, phase)
        assert actual == sum(bool(x) for x in moments)
        zeros = [k for k in range(2, p-1, 2) if moments[k] == 0]
        print("p, rank, maximum, even zeros", p, actual, (p+1)//2, zeros)
    if p == 11:
        assert phase[2] == 0 and pow(3, ((1 << p)-2)//p, (1 << p)-1) != 1
    if p == 31:
        assert ordered[26] == 0 and bernoulli[4] != 0
    if p == 37:
        assert ordered[4] != 0 and bernoulli[32] == 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    exponents = [p for p in range(3, 48, 2) if prime(p)]+[61, 89, 107, 127]
    for p in exponents:
        assert prime(p)
        verify(p)
    print("prime and composite parent entries",
          sum(p-1 for p in exponents if p not in FACTORS),
          sum(p-1 for p in FACTORS))
