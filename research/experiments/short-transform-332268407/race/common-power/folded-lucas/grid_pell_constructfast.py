"""Check algebraic lifts of rational polynomial states on Pell power witnesses."""
from math import gcd
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mat, fmpz_poly

from grid_pell_six import regulator, value

T = fmpz_poly([0, 1])
CUBIC = 2*T**3-2*T+1
SIZE = 332_192_809


def mixed_basis(c):
    z = 88*T**13*(T+c)**2
    basis = []
    for i in range(15):
        k = (2*i+12)//15
        assert -2 <= 15*k-2*i <= 12
        for j in range(3):
            basis.append(T**(i-k)*(T+c)**k*z**j)
    assert sorted(a.degree() for a in basis) == list(range(45))
    return basis


def checks_wheel():
    for k, c in ((6, 177), (14, 687), (64, 27)):
        x = 1 << k
        z = 88*T**13*(T+c)**2
        n = CUBIC(z)
        assert n == 1-176*T**13*(T+c)**2+1_362_944*T**39*(T+c)**6
        assert n(x) == value((x+c) << ((13*k+2)//2))
        assert n.factor()[1] == [(n, 1)]
        basis = mixed_basis(c)
        for i in range(14):
            a, b = basis[3*i], basis[3*i+1]
            lifted = b**3*2-2*a**2*b+a**3
            assert lifted == n*a**3 and lifted(x) % n(x) == 0
        # Each numerator and denominator may already have degree 44.
        f = sum((i % 7-3)*a for i, a in enumerate(basis))
        g = sum((i % 5-2)*a for i, a in enumerate(basis))
        assert n.resultant(f**2+g**2) != 0
        assert (f(x)**2+g(x)**2) % n(x) != 0
        print("Wheel B, c, label bits, basis dimension", k, c, int(n(x)).bit_length(), len(basis))


def compact_state(n, z, w):
    """Find a reduced row of the six-coordinate congruence lattice."""
    weights = [1, z, z*z, -w, -w*z, -w*z*z]
    lattice = fmpz_mat(6, 6)
    lattice[0, 0] = n
    for i in range(1, 6):
        lattice[i, 0] = -weights[i] % n
        lattice[i, i] = 1
    choices = []
    for row in lattice.lll().tolist():
        f, g = fmpz_poly(row[:3]), fmpz_poly(row[3:])
        assert (f(z)-w*g(z)) % n == 0
        if gcd(int(g(z)), n) == 1:
            choices.append((max(abs(int(x)).bit_length() for x in row), f, g))
    return min(choices, key=lambda t: t[0])


def replay(k, c):
    s = (13*k+2)//2
    u = (1 << k)+c
    b = u << s
    z = 22*b*b
    n = value(b)
    assert n == CUBIC(z) and fmpz(n).is_prime()
    # A genuine transition whose identity needs reduction by the cubic.
    cross = 2*T**4-(2*T**2-T)
    assert cross == T*CUBIC and CUBIC.resultant(cross) == 0
    assert cross(z) % n == 0
    order = 2*s+2
    w = pow(5, (n-1) >> order, n)
    states = []
    for _ in range(order-1):
        states.append(compact_state(n, z, w))
        w = w*w % n
    assert w == n-1
    exact = 0
    for (a, f, g), (b_len, h, j) in zip(states, states[1:]):
        resultant = CUBIC.resultant(f**2*j-g**2*h)
        assert resultant % n == 0
        if resultant:
            assert 3*(2*a+b_len+13) > n.bit_length()-1
        else:
            exact += 1
    last, f, g = states[-1]
    resultant = CUBIC.resultant(f**2+g**2)
    assert resultant and resultant % n == 0
    assert 3*(2*last+9) > n.bit_length()-1
    lengths = [t[0] for t in states]
    print("Prime bits, states, minimum/maximum bits, exact transitions, last bits",
          n.bit_length(), len(states), min(lengths), max(lengths), exact, last)


def bounds():
    log2 = arb(2).log()
    assert arb(10).log()*100_000_000/log2 > SIZE
    upper = 332_192_813
    assert arb(10).log()*100_000_001/log2 < upper
    assert gcd(10, 45) == 5 and gcd(3, 45) == 3
    assert 4*45 >= 15*10 and 45 >= 15*3
    assert 1_362_944 == 2**10*11**3 and 176 == 2**4*11
    assert arb(45).log()/log2+44*(arb(1_362_944+177).log()/log2+6*70_852)/45 < 415_900
    assert arb(45).log()/log2+44*arb(1_362_944).log()/(45*log2)+70_852+2 < 70_880
    assert arb(3).log()/log2+2*arb(5).log()/(3*log2) < 4
    cubic_min = regulator()/(3*log2)
    wheel_min = ((1+arb(17).sqrt())/4).log()/(45*log2)
    for degree, cost, minimum, block, cap, gap, span in (
        (3, 4, cubic_min, 29, 64, 20, 8),
        (45, 415_900, wheel_min, 30, 2_000_000, 1, 29),
        (45, 70_880, wheel_min, 30, 1_000, 6, 24),
    ):
        size = arb(SIZE)/degree
        terminal = int(((size-1)/2-cost).ceil().unique_fmpz())
        universal = (upper+2*degree-1)//(2*degree)
        lll = universal+(2*degree+2)//4
        assert degree*(lll+cost) < SIZE
        edge = (size-3*cost-1)/2
        assert minimum*2**(block-1)-cost > edge
        assert (2**gap+1)*(cap+cost)+1 < size
        assert minimum*2**span > cap+cost
        print("Degree, overhead, terminal bits, pigeonhole, LLL, minimum sum, block length",
              degree, cost, terminal, universal, lll, edge.ceil().unique_fmpz(), block)
        print("Cap, missing, window, minimum missing in new wheel",
              cap, gap, span+gap, (95_966_809//(span+gap))*gap)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec, ctx.threads = 160, 1
    start = process_time()
    checks_wheel()
    replay(6, 177)
    replay(14, 687)
    bounds()
    print("CPU seconds", round(process_time()-start, 3))
