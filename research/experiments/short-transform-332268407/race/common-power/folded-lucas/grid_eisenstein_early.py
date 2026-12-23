"""Exact limits on moving the common-power selector to an earlier checkpoint."""
from math import gcd, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly
from gmpy2 import mpz

from grid_eisenstein_monomial import B, four, parameters
from grid_eisenstein_wheel import M, build
from grid_eisenstein_word import multiply, norm

GAP = 626_899
LABEL_BITS = 332_192_806


def ring_power(z, exponent):
    value = 1, 0
    for bit in bin(exponent)[2:]:
        value = multiply(value, value)
        if bit == "1":
            value = multiply(value, z)
    return value


def polynomial_checks(p, position, z, checkpoints):
    """Compare actual prime powers with integer and Eisenstein resultants."""
    a, b, d = position
    if (a+b) % 4:
        b = -b
    kappa = 2*z+1
    omega = -(a*kappa+b)*pow(2*b, -1, p) % p
    assert (omega*omega+omega+1) % p == 0
    assert (a*kappa+b*(1+2*omega)) % p == 0
    gamma = (a+b)//2+b*omega
    assert (a*z+gamma) % p == 0
    for t in (1, 2, 3):
        D = 3**t
        x = int(checkpoints[-1-t] % p)
        assert pow(x, D, p) == omega
        # P(T) = a + bT + dT². Its integer resultant is a norm.
        cyclotomic = fmpz_poly([1]+[0]*(D-1)+[1]+[0]*(D-1)+[1])
        P = fmpz_poly([a, b, d])
        size = abs(int(cyclotomic.resultant(P)))
        assert 0 < size <= (a*a+b*b+d*d)**D < p
        assert (a+b*x+d*x*x) % p != 0

        # For odd D, Res(T^D−omega, alpha+beta*T) = alpha^D+omega*beta^D.
        alpha, beta = (a, b), (d, -1)
        u, v = ring_power(alpha, D)
        y, w = multiply((0, 1), ring_power(beta, D))
        size = norm((u+y, v+w))
        assert 0 < size <= (norm(alpha)+norm(beta))**D < p
        assert (a+b*omega+(d-omega)*x) % p != 0
        # A huge label-dependent coefficient reduces to a small one at p.
        direct = (z*x*x+kappa*x+1)*a
        projected = -gamma*x*x-b*(1+2*omega)*x+a
        assert (direct-projected) % p == 0 and direct % p != 0


def controls(m, factor, expected_hits, expected_gap, expected_plateau):
    A = lcm(*(r for r in range(1, 27) if gcd(r, 6) == 1))
    K = A*A*factor
    z = 3**m*K
    gap = 0
    while 3**(m-gap-1) > 4*(K*3**(gap+1))**2+1:
        gap += 1
    assert gap == expected_gap and 3**(m-gap) > 4*(K*3**gap)**2+1
    positions = four(7, 13)
    labels = [1+z*(z+1)*a*a//d for a, b, d in positions]
    hits = [i for i, n in enumerate(labels) if fmpz(n).is_prime()]
    assert hits == expected_hits
    G = prod(labels[i] for i in hits)
    L = prod(map(mpz, labels))
    H = A*A*K*(z+1)
    x = pow(mpz(2), H, L)
    start = m-1-gap
    checkpoints = []
    earlier = []
    for s in range(m):
        selected = gcd(L, x*x+x+1)
        if s < start:
            if selected > 1:
                earlier.append((s, selected))
        else:
            assert gcd(L, x-1) == expected_plateau
            assert selected == (G if s == m-1 else 1)
            checkpoints.append(x)
        x = pow(x, 3, L)
    assert gcd(L, x-1) == expected_plateau*G
    assert checkpoints[-1] == pow(mpz(2), A*A*z*(z+1)//3, L)
    assert len(checkpoints) == gap+1
    # Try several powers of the earliest checkpoint and all relevant orders.
    for j, loss in ((1, 0), (2, 0), (3, 1), (9, 2), (10, 0)):
        y = pow(checkpoints[0], j, L)
        for h in range(1, gap+3):
            selected = gcd(L, y*y+y+1)
            assert selected == (G if h+loss == gap+1 else 1)
            y = pow(y, 3, L)
    for i in hits:
        polynomial_checks(labels[i], positions[i], z, checkpoints)
    print("m, F, gap, earlier nontrivial gcds, plateau, selected a",
          m, factor, gap, earlier, expected_plateau, [positions[i][0] for i in hits])
    return G


def full_size():
    _, A = parameters()
    F, _, _ = build()
    K = F*A*A
    with ctx.workprec(160):
        log2 = arb(2).log()
        log3 = arb(3).log()/log2
        excess = (M-3*GAP)*log3 - 2*arb(int(K)).log()/log2 - 2
        assert 1 < excess < 2 and excess-3*log3 < 0
        print("First stage and excess bits here and one earlier", M-1-GAP,
              excess, excess-3*log3)
        # A single small ratio buys seven additional checkpoints.
        d = 63_841*65_437
        assert (1, 74_633, d) in four(63_841, 65_437)
        assert fmpz(63_841).is_prime() and fmpz(65_437).is_prime()
        local = excess+2+arb(d).log()/log2-21*log3
        assert local > 1
        assert excess+2+2*arb(B).log()/log2-24*log3 < 0
        print("Additional stages and local excess bits", 7, local)
        assert 100_000_000*arb(10).log()/log2 > LABEL_BITS
        for t in range(12, 18):
            D = 3**t
            bits = LABEL_BITS//(2*D)
            assert 2*bits*D < LABEL_BITS
            print("t, Eisenstein degree, safe log2 coefficient sum", t, D, bits)
        D = 3**13
        assert (arb(D).log()/log2+186)*D < LABEL_BITS
        assert (19+5*17)*2*D < LABEL_BITS
        for t, energy in ((16, 210), (17, 5)):
            assert arb(energy).log()*3**t < LABEL_BITS*log2
            assert arb(energy+1).log()*3**t > LABEL_BITS*log2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    first = controls(176, 61*79, [0, 1], 29, 236_411_797)
    assert first % 79**2 != 1
    controls(176, 61*79*57_829, [], 23, 101_617)
    controls(282, 1, [1], 70, 1_171)
    full_size()
    print("CPU seconds", process_time()-start)
