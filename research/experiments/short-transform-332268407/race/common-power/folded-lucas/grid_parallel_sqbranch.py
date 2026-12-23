"""Physical mod-27 parity on 2*3^e-t² via a characteristic-three elliptic transfer."""
from itertools import product
from math import comb, isqrt
from time import process_time

from flint import ctx, fmpz, fq_default_ctx, nmod_poly

T = nmod_poly([0, 1], 8)
ZERO = T*0
ONE = ZERO+1
CYCLIC = T**9-1
CLASSES = [t for t in range(1, 14) if t % 3]
LARGE_CYCLIC = T**27-1
LARGE_CLASSES = [t for t in range(1, 41) if t % 3]
WEIGHTS = {5:18, 6:15, 7:18, 9:5, 10:9, 12:12, 13:18}


def local_matrix(a, h=9):
    """Entry i,j is the coefficient of X^(3j-i) in (X³+X²-a)^h."""
    table = [a*0 for _ in range(3*h+1)]
    for r in range(h+1):
        for s in range(h+1-r):
            table[3*r+2*s] += comb(h, r)*comb(h-r, s)*(-a)**(h-r-s)
    size = 3*h//2
    return [[table[3*j-i] if 0 <= 3*j-i <= 3*h else a*0
             for j in range(1, size+1)] for i in range(1, size+1)]


def certify_local():
    x = nmod_poly([0, 1], 27)
    vector = [0*x+int(j == 9) for j in range(1, 14)]
    for i in reversed(range(7)):
        matrix = local_matrix(x**(3**i))
        if i == 0:
            denominator = vector[8]
        vector = [sum((value*entry for value, entry in zip(vector, row)), x*0)
                  for row in matrix]
    quotient = 1+18*x+18*x**2+24*x**3+18*x**6+18*x**9
    assert vector[8] == denominator*quotient
    delta = quotient-1
    assert delta-14*delta**2 == 18*x+18*x**2+24*x**3+18*x**9
    print("Local quotient modulo 27", quotient)


def logarithm(unit):
    """Truncated logarithm on the subgroup of units 1 mod 3."""
    assert unit % 3 == 1
    value = (unit-1)//3
    return (value+3*value*value) % 9


def log81(unit):
    assert unit % 3 == 1
    v = (unit-1)//3
    return (v-15*v*v+3*v**3) % 27


def trace_reduction(poly):
    """Collapse exponents 3j to j under a Teichmüller trace."""
    result = {}
    for degree, coeff in enumerate(poly.coeffs()):
        if not coeff:
            continue
        assert degree
        while degree % 3 == 0:
            degree //= 3
        result[degree] = (result.get(degree, 0)+int(coeff)) % 27
    return {i:c for i,c in result.items() if c}


def certify81():
    x = nmod_poly([0,1], 81)
    matrix = local_matrix(x, 27)
    v = [0*x+int(i == 27) for i in range(1, 41)]
    for _ in range(4):
        w = [f.compose(x**3) for f in v]
        image = [sum((a*b for a,b in zip(row,w)), x*0) for row in matrix]
        multiplier = image[26]
        delta = multiplier-1
        inverse = 1-delta+delta**2-delta**3
        assert multiplier*inverse == 1
        last = v
        v = [a*inverse for a in image]
    assert v == last and v[26] == 1
    assert not any(int(c)%3 for c in delta.coeffs())
    a = nmod_poly([int(c)//3 for c in delta.coeffs()], 27)
    assert trace_reduction(a-15*a*a+3*a**3) == {1:26,2:24,4:9}
    w = nmod_poly([0,1],27)
    sums = [2,w]
    for _ in range(2,10):
        sums.append(w*sums[-1]-w**3*sums[-2])
    relative = trace_reduction(-sums[9]-3*sums[6]+9*sums[4])
    assert relative == trace_reduction(nmod_poly([WEIGHTS.get(i,0) for i in range(14)], 27))
    print("Mod-81 multiplier degree and relative trace", multiplier.degree(), relative)


def exponent(elementary):
    """Additive character exponent on a multiset closed under Frobenius."""
    a, b, c, d = (list(elementary)+[0]*4)[:4]
    s1 = a**3 - 3*a*b + 3*c
    s2 = a*a-2*b
    s4 = a*s1-b*s2+c*a-4*d
    return (8*s1+6*s2+3*s4) % 9


def character(n):
    return (0, 1, -1)[n % 3]


def polynomials():
    # Coefficients of monic polynomials are encoded as elementary symmetrics.
    result = []
    for left, right in product(range(2), repeat=2):
        coeffs = [ONE]
        for degree in range(1, 6):
            sums = [0]*9
            for data in product(range(3), repeat=degree):
                norm = data[-1]
                other = 1+sum((-1)**j*a for j, a in enumerate(data, 1))
                weight = character(norm)**left * character(other)**right
                sums[exponent(data)] += weight
            coeffs.append(nmod_poly(sums, 8))
        regular = (left == right == 0)
        if regular:
            coeffs = [ONE]+[b-3*a for a,b in zip(coeffs, coeffs[1:])]
            assert not coeffs[-1]
        while not coeffs[-1]:
            coeffs.pop()
        result.append(((-1)**(left+right), regular, coeffs))
    return result


def phase81(data):
    powers = [0]
    for k in range(1, 14):
        direct = k*data[k-1] if k <= len(data) else 0
        others = sum(data[i-1]*powers[k-i] for i in range(1, min(k, len(data)+1)))
        powers.append((-direct-others) % 27)
    return sum(weight*powers[k] for k, weight in WEIGHTS.items()) % 27


def suffix_phases(data):
    # Partial derivative of the k-th power sum with respect to c_i is
    # -k [X^(k-i)] (1+c_1 X+...+c_n X^n)^(-1).
    reciprocal = [1]
    for k in range(1, 7):
        reciprocal.append(-sum(data[i-1]*reciprocal[k-i] for i in range(1,k+1)))
    return [(-sum(k*w*reciprocal[k-i] for k,w in WEIGHTS.items() if k>=i)) % 27
            for i in range(7, 15)]


def polynomials81():
    sums = [[[0]*27 for _ in range(15)] for _ in range(4)]

    def add(n, phase, norm, other, multiplicity):
        a, b = character(norm), character(other)
        for row, value in zip(sums, (1,b,a,a*b)):
            row[n][phase] += value*multiplicity

    add(0, 0, 1, 1, 1)
    for n in range(1,7):
        for data in product(range(3), repeat=n):
            phase = phase81(data)
            add(n, phase, (-1)**n*data[-1], 1+sum(data), 1)
            if n < 6:
                continue
            states = {(phase, (1+sum(data)) % 3): 1}
            for degree, slope in enumerate(suffix_phases(data), 7):
                following = {}
                assert slope % 9 == 0
                for (start, other), count in states.items():
                    for tail in range(3):
                        new = ((start+slope*tail)%27, (other+tail)%3)
                        add(degree, new[0], (-1)**degree*tail, new[1], count)
                        following[new] = following.get(new, 0)+count
                states = following
    table = []
    for index, sign in enumerate((1,-1,-1,1)):
        coeffs = [nmod_poly(entries, 8) for entries in sums[index]]
        if index == 0:
            coeffs = [ONE]+[b-3*a for a,b in zip(coeffs, coeffs[1:])]
            assert not coeffs[-1]
        while not coeffs[-1]:
            coeffs.pop()
        table.append((sign, index==0, coeffs))
    return table


def multiply(a, b, poly, modulus):
    """Multiply recurrence remainders over the cyclic coefficient ring."""
    d = len(a)
    out = [ZERO]*(2*d-1)
    for i, left in enumerate(a):
        for j, right in enumerate(b):
            out[i+j] = out[i+j]+left*right
    for i in reversed(range(d, len(out))):
        for k in range(1, d+1):
            out[i-k] = out[i-k]-out[i]*poly[k]
    return [value % modulus for value in out[:d]]


def log_coefficient(poly, e, modulus):
    """Read [X^e] X L'/L from a denominator with constant term one."""
    d = len(poly)-1
    initial = [ZERO]
    for n in range(1, d+1):
        result = n*poly[n]
        for i in range(1, n):
            result -= poly[i]*initial[n-i]
        initial.append(result % modulus)
    if e <= d:
        return initial[e]
    result = [ONE]+[ZERO]*(d-1)
    power = [ZERO, ONE]+[ZERO]*(d-2)
    k = e-1
    while k:
        if k % 2:
            result = multiply(result, power, poly, modulus)
        k //= 2
        if k:
            power = multiply(power, power, poly, modulus)
    return sum((a*b for a,b in zip(result, initial[1:])), ZERO) % modulus


def raw(e, table, modulus=CYCLIC):
    parity = ZERO
    for sign, regular, poly in table:
        part = log_coefficient(poly, e, modulus)
        if regular:
            part += pow(3, e, 8)
        parity += sign*part
    assert all(int(parity[i]) in (0, 4) for i in range(modulus.degree()))
    return parity


def cells(e, table):
    assert e >= 3 and e % 2 == 1
    parity = raw(e, table)
    return [int(parity[logarithm(-2*t*t)])//4 for t in CLASSES]


def cells81(e, table):
    assert e >= 7 and e % 2 == 1
    parity = raw(e, table, LARGE_CYCLIC)
    return [int(parity[log81(-2*t*t)])//4 for t in LARGE_CLASSES]


def certify_period(table):
    degree = 1+sum(len(p)-1 for _, _, p in table)
    assert degree == 18
    for e in range(1, degree+1):
        assert raw(e, table) == raw(e+126, table)
    rows = [cells(2*i+3, table) for i in range(63)]
    for shift in (9, 21):
        for j in range(9):
            assert any(row[j] != rows[(i+shift)%63][j] for i, row in enumerate(rows))
    for i, row in enumerate(rows):
        parent = [sum(bit for t, bit in zip(CLASSES, row) if t % 9 in (r, 9-r)) % 2
                  for r in (1, 2, 4)]
        assert parent == ([1, 1, 1], [1, 0, 0], [0, 0, 1])[i%3]
    print("Certified period 63 odd-exponent steps for each physical class")


def independent(e, modulus=27):
    total = 2*3**e
    expected = {t: 0 for t in range(1, modulus//2+1) if t%3}
    for t in range(1, isqrt(total)+1, 2):
        if t % 3:
            factors = fmpz(total-t*t).factor()
            divisors = 1
            for _, power in factors:
                divisors *= power+1
            expected[min(t % modulus, (-t) % modulus)] ^= (divisors//2) % 2
    return list(expected.values())


def finite_check(table):
    """Count actual points over F_729 and read the trace without using the transfer."""
    e = 3
    field = fq_default_ctx(3, 2*e, "u")
    values = [field(list(digits)) for digits in product(range(3), repeat=2*e)]
    squares = {x*x for x in values}
    monomials = [x**3+x*x for x in values]
    traces = {t: 0 for t in CLASSES}
    for u in values:
        if u**27 != 1-u or u in squares:
            continue
        w = u*(1-u)
        a = w*u
        trace = -sum(0 if x == a else (1 if x-a in squares else -1) for x in monomials)
        t = isqrt(27-trace//2)
        assert trace == 54-2*t*t
        roots = [w, w**3, w**9]
        sym = [sum(roots, field(0)), w*w**3+w*w**9+w**3*w**9, w*w**3*w**9]
        assert exponent([int(x) for x in sym]) == logarithm(trace)
        traces[t] += 1
    assert [n//2 % 2 for n in traces.values()] == cells(e, table)
    print("Direct F_729 trace multiplicities", [(t,n) for t,n in traces.items() if n])


def main():
    certify_local()
    table = polynomials()
    print("L numerator degrees", [len(p)-1 for _, _, p in table])
    finite_check(table)
    certify_period(table)
    for e in range(3, 20, 2):
        row = cells(e, table)
        assert row == independent(e)
        print("Direct parity check", e, row)
    start = process_time()
    for e in (209_592_651, 218_103_833, 536_870_879):
        row = cells(e, table)
        print("Physical residue classes with odd parity", e, [t for t,b in zip(CLASSES, row) if b])
    print("Three large queries CPU", round(process_time()-start, 4))
    start = process_time()
    certify81()
    deeper = polynomials81()
    print("Mod-81 numerator degrees", [len(p)-1 for _, _, p in deeper])
    for e in range(7, 20, 2):
        assert cells81(e, deeper) == independent(e, 81)
    print("Mod-81 checks and precomputation CPU", round(process_time()-start, 4))
    start = process_time()
    for e in (209_592_651, 218_103_833, 536_870_879):
        row = cells81(e, deeper)
        parent = [sum(b for t,b in zip(LARGE_CLASSES,row) if t%27 in (r,27-r))%2
                  for r in CLASSES]
        assert parent == cells(e, table)
        print("Odd classes mod 81", e, [t for t,b in zip(LARGE_CLASSES, row) if b])
    print("Three deeper queries CPU", round(process_time()-start, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    main()
