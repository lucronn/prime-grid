"""Fixed trace signs on genuine mirrored pixel quartets with scaled p and s."""
from math import gcd

from flint import ctx, fmpz

from grid_record_minus import trace
from grid_record_strip import A, P, S, V, certificate

LEFT = 152_509_831
RIGHT = 246_682_195
MIRROR = -752_368
WIDTH = 32_767
LAST = (WIDTH*WIDTH+1)//2
TRIAL = 3*5*7*11*13*17*19


def checkpoints(n, p, s):
    """Signs at X and the three unweighted checkpoints, starting at u=3."""
    stops = (s-1, p+(s-1)//2, s+p, s+2*p-2)
    value = 3
    result = []
    for i in range(stops[-1]+1):
        if i in stops:
            current = -value if i == s-1 else value
            result.append(int(fmpz(current).jacobi(n)))
        value = (value*value-2) % n
    return tuple(result)


def columns():
    p, s = 59, 117
    radius = 1 << (p+(s-1)//2)
    c = ((1 << p)-1) << ((s-1)//2)
    base = 2*(c*A)**2
    assert 32*A*A << p <= 1 << s and s < 2*p
    assert RIGHT-LEFT == 2874*WIDTH+6
    witnesses = {False: {}, True: {}}
    total = primes = 0
    for v in range(-376186, -5914907, -5):
        w = MIRROR-v
        assert -V <= v < w <= V
        labels = (LEFT+2*v, RIGHT+2*v, LEFT+2*w, RIGHT+2*w)
        if gcd(labels[0]*labels[1]*labels[2]*labels[3], TRIAL) != 1:
            continue
        z = 1+radius*v
        n = base-z*z
        other = base-(1+radius*w)**2
        if gcd(c*A, z) != 1 or gcd(n*other, TRIAL) != 1:
            continue
        if any((LAST-label) % WIDTH < 6 for label in labels[::2]):
            continue
        if not all(fmpz(label).is_prime() for label in labels):
            continue
        assert fmpz(5).jacobi(n) == -1
        total += 1
        prime = bool(fmpz(n).is_prime())
        primes += prime
        group = witnesses[prime]
        if len(group) == 16:
            continue
        signs = checkpoints(n, p, s)
        if 0 not in signs and signs not in group:
            assert certificate(fmpz(n), A, p, s, v, fmpz(3)) == prime
            group[signs] = (v, n)
    assert (total, primes) == (1563, 38)
    assert len(witnesses[True]) == len(witnesses[False]) == 16
    print("Qualifying quartets, left primes", total, primes)
    print("Signs, v prime, v composite")
    for signs in sorted(witnesses[True]):
        label = "".join("+" if sign > 0 else "-" for sign in signs)
        print(label, witnesses[True][signs][0], witnesses[False][signs][0])
    return witnesses[True][(1, -1, -1, -1)][1], s


def short_order(n, s):
    """Produce an admissible seed with order exactly 2^s on a control prime."""
    k = (n+1) >> s
    assert k % 2 and k << s == n+1
    u = int(trace(3, k, n))
    d = pow(u-2, (n+1)//4, n)
    if d % 2 == 0:
        d = n-d
    assert d > 45 and (d*d+2) % n == u and fmpz(d*d+4).jacobi(n) == -1
    assert trace(u, 1 << (s-1), n) == n-2
    print("Admissible pure two-power seed confirmed at bit length", n.bit_length())


def raw_powers():
    """Low fixed iterations only. The large indices are handled by the order bound."""
    count = 0
    for d in range(1, 46, 2):
        t = fmpz(d*d+2)
        for i in range(11):
            assert t % 8 == (3 if i == 0 else 7)
            assert t.gcd(pow(fmpz(2), P, t)-1) == 1
            count += 1
            t = t*t-2
    assert S-1 >= P-1 and (P, S) == (110564921, 111062969)
    print("Coprime early powers", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    raw_powers()
    short_order(*columns())
