"""Independence polynomial of a single cycle for the two smooth label families."""
from fractions import Fraction
from math import comb, gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz

from grid_parallel_transfer import smooth_constant


def constants():
    base = smooth_constant()
    assert base.bit_length() == 142744
    assert 36*(1 << 27)+13 < 1 << 33
    assert (6*(1 << 27)+1)**2 < 1 << 60
    assert 4*144*4 < 49**2 and 4*144*128 < 289**2
    assert 144*(1 << 59) > 1 << 66
    assert 4*142743-66 == 570906 and 4*142744 == 570976
    for b, height in ((82, 1177988), (190, 667053)):
        assert (2*b+118)*height+3 < 332192810
        assert 149+2*(1142005+b)*145 < 332192810
        print("Denominator bits per step, local norm bit bound, shared norm bit bound",
              b, (2*b+118)*height+3, 149+2*(1142005+b)*145)
    # Prime-size transfer index K = 2^(m-2) W Lambda^2, with disjoint blocks.
    L = fmpz.primorial_ui(2_000_000)//6*base
    half_step, multiple = 12*L, L*base**2
    m = 160_044_210
    assert (multiple*multiple).bit_length() < m
    assert 2*m-2+((half_step*multiple)**2).bit_length() == 332_763_771


def cycle_coefficient(K, k):
    return comb(K-k, k)+(comb(K-k-1, k-1) if k else 0)


def explicit():
    for K in (4, 8, 12, 16):
        tally = [0]*(K//2+1)
        for subset in range(1 << K):
            if subset & (subset >> 1) or (subset & 1 and subset >> (K-1)):
                continue
            tally[subset.bit_count()] += 1
        assert tally == [cycle_coefficient(K, k) for k in range(K//2+1)]
        for a in range(1, 17):
            t = a*(a+1)
            assert sum(c*t**k for k, c in enumerate(tally)) == a**K+(a+1)**K
    print("Literal subset counts and integer evaluations passed")


def edge(q, d, v, height):
    """Generate signed coefficients specialized at K=-v/4, weight x=-144d²/q²."""
    x = Fraction(-144*d*d, q*q)
    low = [Fraction(1)]
    high = [Fraction(2)]
    for k in range(height):
        ratio = Fraction(-(v+8*k)*(v+8*k+4), 4*(k+1)*(v+4*k+4))
        low.append(low[-1]*x*ratio)
        ratio = Fraction(v*v-64*k*k, 64*(2*k+2)*(2*k+1))
        high.append(high[-1]*ratio/x)
    scale = (q*q*d*d*2**12*9)**height
    assert all(scale % term.denominator == 0 for term in low+high)
    if v == 1:
        assert all(0 < 4*y < x for x, y in zip(low, low[1:]))
        def val2(t):
            n, d0 = abs(t.numerator), t.denominator
            return (n & -n).bit_length()-(d0 & -d0).bit_length()
        assert all(val2(a) > val2(b) for a, b in zip(high, high[1:]))
    return low, high


def mod(t, n):
    return t.numerator * pow(t.denominator, -1, n) % n


def signed_sums(terms, n):
    sums = {0}
    for term in terms:
        values = {(s+a*term) % n for s in sums for a in (-1, 0, 1)}
        assert len(values) == 3*len(sums)
        sums = values
    return sums


def edges_at_prime(p, q, d, K, v, height=5):
    t = -144*d*d*pow(q*q, -1, p) % p
    z = pow(t, K//2, p)
    assert z*z % p == p-1
    low, high = edge(q, d, v, height)
    values = []
    for k in range(height+1):
        # Exact factorial products at the original positive index, taken modulo p.
        a = 1 if not k else K*prod(K-i for i in range(k+1, 2*k))//prod(range(1, k+1))
        b = 2 if not k else K*prod(K//2+i for i in range(1-k, k))//prod(range(1, 2*k+1))
        assert a*pow(t, k, p) % p == mod(low[k], p)
        assert b*pow(t, K//2-k, p) % p == z*mod(high[k], p) % p
        values.append((mod(low[k], p), z*mod(high[k], p) % p))
    pieces = [signed_sums(group, p) for group in zip(*values)]
    assert pieces[0] & pieces[1] == {0}
    return 3**(2*(height+1))-1


def reduced():
    L0 = 5*7*17*19*31*43
    js = [(j, 1) for j in range(289, 1058) if (L0*L0)%j == 0]
    js += [((6*d+1)**2, d) for d in (1, 5, 7)]
    assert len(js) == 19
    results, hits, shortened = set(), [], []
    old_seconds = new_seconds = separate_seconds = 0.
    checked = 0
    for i in range(16):
        L = 35*L0*(6*i+1)
        m = 4*L.bit_length()+36
        U = (L*L) << m
        a = 144*U
        b = a+1
        C = U*b
        K = C*L0**4//4
        numbers = [1+C*q*q//(d*d) for q, d in js]
        assert results.isdisjoint(numbers)
        results.update(numbers)
        assert all(n % 24 == 17 and 2*n < 1 << (3*m) for n in numbers)
        truth = [bool(fmpz(n).is_prime()) for n in numbers]
        expected = prod(n for n, flag in zip(numbers, truth) if flag)
        M = fmpz(lcm(*numbers))
        start = process_time()
        old = pow(fmpz(3), K, M)
        first = (old*old+1).gcd(M)
        old_seconds += process_time()-start
        start = process_time()
        rho = a*pow(fmpz(b), -1, M) % M
        value = pow(rho, K, M)
        combined = (value+1).gcd(M)
        new_seconds += process_time()-start
        start = process_time()
        decisions = [pow(fmpz(3), n//2, fmpz(n)) == n-1 for n in numbers]
        separate_seconds += process_time()-start
        assert int(combined) == int(first) == expected
        assert truth == decisions
        short = (pow(rho, C//4, M)+1).gcd(M)
        assert expected % short == 0
        if short > 1:
            shortened.append(i)
        # Direct trace in the two eigenvalues; also verify every local exponent.
        assert (pow(fmpz(a), K, M)+pow(fmpz(b), K, M)).gcd(M) == expected
        for n, (q, d), flag in zip(numbers, js, truth):
            assert (L0**2*d)%q == 0
            v = (L0**2*d//q)**2
            local = (n-1)//4
            assert K == v*local
            assert (pow(rho % n, local, fmpz(n))+1).gcd(n) == (n if flag else 1)
            if flag:
                checked += edges_at_prime(n, q, d, local, 1)
                checked += edges_at_prime(n, q, d, K, v)
                hits.append((i, q, d))
    assert len(results) == 304 and checked == 5_314_400
    assert hits == [(0, 961, 5), (4, 301, 1), (6, 961, 5), (11, 527, 1), (13, 475, 1)]
    assert shortened == []
    print("Inputs, prime positions (i,q,d), signed sums checked", len(results), hits, checked)
    print("Prime-producing batches after dropping L0^4", shortened)
    print("CPU seconds previous power, cycle ratio, separate", old_seconds, new_seconds, separate_seconds)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    constants()
    explicit()
    reduced()
