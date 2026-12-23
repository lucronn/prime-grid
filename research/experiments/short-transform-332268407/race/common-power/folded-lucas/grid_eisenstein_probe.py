"""One-sided small-prime probes and exact CRT checks for the original wheel."""
from itertools import combinations
from math import comb, gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz
from gmpy2 import mpz

from grid_eisenstein_angles import parameters
from grid_eisenstein_monomial import B, four
from grid_eisenstein_trit import angular_mass
from grid_eisenstein_wheel import CUTOFF, M, balanced, product, segments


def read_mass(denominator, primes, K, m, J):
    """Decode a mass mod Q from the independent observations D mod q²."""
    Q = prod(primes)
    assert K % (Q*J) == 0
    unit = pow(3, m, Q)*int(K//(Q*J) % Q) % Q
    inverse = pow(unit, -1, Q)
    total = 0
    for q in primes:
        residue = int(denominator % (q*q))
        assert residue % q == 1
        observation = residue//q
        other = Q//q
        weight = pow(other % q, -1, q)
        local_mass = -observation*weight*(inverse % q) % q
        total += other*(weight*local_mass % q)
    return total % Q


def reduced_denominator(power, L):
    """Return both operands to check the projection before and after cancellation."""
    Bstar = 1+(L-1)**2*power*(power+1)
    assert Bstar % L == (power*power+power+1) % L
    return Bstar, Bstar//gcd(Bstar, L)


def controls():
    A = lcm(*(v for v in range(1, 27) if gcd(v, 6) == 1))
    m = 176
    U = 3**m
    J = 7*13
    positions = four(7, 13)
    probes = (61, 79)
    Q = prod(probes)
    assert Q > 4*len(positions)*J
    assert all(fmpz(q).is_prime() and q % 3 == 1 for q in (*probes, 1+12*Q))
    projections = []
    counts = {}
    for F in (Q, Q*(1+12*Q)):
        K = A*A*F
        z = U*K
        assert U > 64*K*K and gcd(K, 6) == 1
        E = A*A*z*(z+1)//3
        labels = [1+z*(z+1)*a*a//d for a, _, d in positions]
        flags = [bool(fmpz(n).is_prime()) for n in labels]
        assert flags == ([True, True, False, False] if F == Q else [False]*4)
        assert all(E % (q*(q-1)) == 0 for q in probes)
        raw = pow(2, E, Q*Q)
        assert raw == pow(2, 3*E, Q*Q) == 1
        entire = prod(map(mpz, labels))
        value = pow(mpz(2), E, entire)
        for k in range(len(labels)+1):
            for subset in combinations(range(len(labels)), k):
                L = prod((mpz(labels[i]) for i in subset), start=mpz(1))
                hits = [i for i in subset if flags[i]]
                expected = prod(labels[i] for i in hits)
                mass = sum(positions[i][0]**2 for i in hits)
                r = value % L
                Bstar, D = reduced_denominator(r, L)
                changed, other = reduced_denominator(pow(r, 3, L), L)
                assert Bstar//D == expected and changed == other
                assert Bstar % (Q*Q) == changed % (Q*Q) == 1
                assert read_mass(D, probes, K, m, J) == mass
                assert read_mass(other, probes, K, m, J) == 0
                for q in probes:
                    assert (D % (q*q) == 1) == (mass % q == 0)
                    assert (expected % (q*q) == 1) == (mass % q == 0)
                counts[len(hits)] = counts.get(len(hits), 0)+1
                if k == len(labels):
                    projections.append(([n % (Q*Q) for n in labels], raw, Bstar % (Q*Q)))
                    readings = [int(D % (q*q)) for q in probes]
                    assert readings == ([1, 712] if F == Q else [1, 1])
                    print("F, L projection, hits, mass, D projections", F, L % (Q*Q),
                          len(hits), mass, readings)
    assert projections[0] == projections[1]
    assert counts == {0: 20, 1: 8, 2: 4}
    print("Reduced subsets by prime count", counts)


def wheel_primes():
    """Stream the wheel, retaining the first and last blocks for CRT tests."""
    count = weights = 0
    parts = []
    first = []
    last = []
    raw = []
    for primes in segments(CUTOFF):
        extra = primes[(primes > 2*B) & (primes % 3 == 1)]
        count += len(extra)
        weights += sum(len(extra)-int(extra.searchsorted(1 << i)) for i in range(1, 27))
        parts.append(product(extra.tolist()))
        if not first:
            first = extra[:3_000].tolist()
            raw = extra[(extra % 12 == 7) & (extra < 12*B)][:3_000].tolist()
        last = (last+extra[-2_000:].tolist())[-2_000:]
    F = balanced(parts)
    assert count == 2_190_730 and F.bit_length() == 53_993_680
    assert last[-1] == 74_999_959 and last[-1]**2 < 2**53
    assert weights == 52_883_368
    return F, count, weights, first, last[::-1], raw


def covering_prefix(primes, bound):
    Q = 1
    for i, q in enumerate(primes):
        Q *= q
        if Q >= bound:
            print("Count, endpoints, Q bits, Q² bits", i+1, primes[0], q,
                  Q.bit_length(), (Q*Q).bit_length())
            return primes[:i+1]
    raise AssertionError("Insufficient product")


def full_grid():
    A, split, x, y, _ = parameters()
    J, all_mass = angular_mass(split, x, y)
    n = 4*comb(len(split), 2)
    assert 0 < all_mass < 4*n*J
    assert J == prod(split.tolist()) and J.bit_length() == 46_882
    assert all_mass.bit_length() == 46_907 and (4*n*J).bit_length() == 46_908
    F, count, weights, first, last, raw = wheel_primes()
    K = F*A*A
    assert K % 1_000_000_007 == 249_542_350
    small = covering_prefix(first, 4*n*J)
    large = covering_prefix(last, 4*n*J)
    constant = covering_prefix(raw, 4*n*J)
    assert (len(small), len(large), len(constant)) == (2710, 1794, 2673)
    assert prod(large[:-1]) < all_mass and prod(small[:-1]) < all_mass
    for q in constant:
        odd = (q-1)//2
        assert q % 12 == 7 and (q-1)//6 <= 2*B
        while odd % 3 == 0:
            odd //= 3
        assert A % odd == 0
    error = (len(small)-1)/count
    weighted = (all_mass.bit_length()-1)/weights
    print("Wheel size, maximum q, J and mass bits", count, large[0],
          J.bit_length(), all_mass.bit_length())
    print("Uniform miss bound, two draws, weighted bound", error, error*error, weighted)

    # Two deliberately chosen full-scale positions. No primality is assumed.
    pair = [(13, 81, 4963), (19, 15, 259)]
    assert pair[0] in four(7, 709) and pair[1] in four(7, 37)
    mass = sum(J*a*a//d for a, _, d in pair)
    assert mass % small[0] == 0 and mass % small[1] != 0
    for probes in (small, large, constant):
        Q = prod(map(mpz, probes))
        square = Q*Q
        z = pow(mpz(3), M, square)*(K % square) % square
        T = z*(z+1) % square
        assert gcd(T//Q, Q) == 1 and T % Q == 0
        G = prod(1+T*a*a*pow(d, -1, square) % square for a, _, d in pair) % square
        D = pow(G, -1, square)
        assert read_mass(D, probes, K, M, J) == mass
        if probes is small:
            assert D % (small[0]**2) == 1 and D % (small[1]**2) != 1
    print("Full-scale planted pair passed all three CRT checks")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    controls()
    full_grid()
    print("CPU seconds", process_time()-start)
