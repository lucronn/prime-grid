"""Prime yield of uniform positive and primitive x²+12y² pairs on the affine grid."""
from contextlib import redirect_stdout
from io import StringIO
from math import gcd, isqrt, prod

from flint import arb, ctx, fmpz

from grid_affine_depth import BITS, LEAVES, M, N, TWO, W, primary
from grid_order_new_theta36_line import K_BITS
from grid_strip_holdout import small_primes


def chi(p):
    return 1 if p % 3 == 1 else -1


def conic(p):
    """Positive norm one modulo p > 3 via lines through (1, 0)."""
    yield 1, 0
    for t in range(p):
        den = (1+12*t*t) % p
        if den:
            inv = pow(den, -1, p)
            yield (1-2*inv) % p, -2*t*inv % p


def exceptions():
    for n, expected in [(13*5**2, (1, 0)), (13**3, (2, 1))]:
        pairs = [(x, y) for x in range(1, isqrt(n)+1)
                 for y in range(1, isqrt(n//12)+1) if x*x+12*y*y == n]
        assert (len(pairs), sum(gcd(x, y) == 1 for x, y in pairs)) == expected


def reduced(q, bits):
    """Enumerate every CRT class and lift, then cross-check by independent rows."""
    X = 1 << bits
    S = 24*q
    r = 1+12*q
    K = (X+S-1)//S
    low = r+K*S
    end = low+K*S
    assert fmpz(q).is_prime() and X < low < end < 3*X < q**3
    base = [(x, y) for x in range(24) for y in range(24) if (x*x+12*y*y)%24 == 13]
    local = list(conic(q))
    assert len(base) == 96 and len(local) == len(set(local)) == q-chi(q)
    assert set(local) == {(x, y) for x in range(q) for y in range(q)
                          if (x*x+12*y*y)%q == 1}
    xmax, ymax = isqrt(end-1), isqrt((end-1)//12)
    inv = pow(24, -1, q)
    pairs = set()
    for u, v in local:
        for a, b in base:
            x0 = a+24*((u-a)*inv % q)
            y0 = b+24*((v-b)*inv % q)
            for x in range(x0, xmax+1, S):
                for y in range(y0, ymax+1, S):
                    if low <= x*x+12*y*y < end:
                        pairs.add((x, y))
    columns = {}
    for x in range(1, xmax+1):
        columns.setdefault(x*x % S, []).append(x)
    check = {(x, y) for y in range(1, ymax+1)
             for x in columns.get((r-12*y*y) % S, [])
             if low <= x*x+12*y*y < end}
    assert pairs == check
    total, primitive = [0]*K, [0]*K
    for x, y in pairs:
        i, rem = divmod(x*x+12*y*y-low, S)
        assert rem == 0
        total[i] += 1
        primitive[i] += gcd(x, y) == 1
    prime = [bool(fmpz(n).is_prime()) for n in range(low, end, S)]
    assert [a == b == 1 for a, b in zip(total, primitive)] == prime
    print("q, labels, primes, all pairs, primitive, false sole, false sole primitive",
          q, K, sum(prime), len(pairs), sum(primitive),
          total.count(1)-sum(prime), primitive.count(1)-sum(prime))
    for bound in (19, 127):
        wheel = prod(small_primes(bound))
        keep = [i for i in range(K) if gcd(low+i*S, wheel) == 1]
        assert sum(prime[i] for i in keep) == sum(prime)
        print("  screen, labels, pairs, primitive", bound, len(keep),
              sum(total[i] for i in keep), sum(primitive[i] for i in keep))


def lattice_bounds():
    # Absolute relative error from the two ellipse boundaries at every m <= D.
    S_bits = LEAVES*BITS+(4*W).bit_length()
    D_bits = 25_000_000
    assert K_BITS == N-S_bits and S_bits == 110_948_890
    assert 10+S_bits+24_700_000+D_bits < N//2-5_000_000
    # tau(n) <= 16^65536 n^(1/16), using e+1 <= 16 * 2^(e/16).
    assert all(e+1 <= 16*TWO**(arb(e)/16) for e in range(64))
    assert arb(65)/64 < TWO**(arb(1)/16)
    tau_bits = 4*65536+(N+17)//16
    assert tau_bits + 3_000_000 < min(D_bits, K_BITS-N//2-1)
    assert 2*LEAVES*TWO**-511 < TWO**-492


def finite_products():
    """Outward-directed 96-bit rational bounds for the three Euler products."""
    unit = 1 << 96
    bottom, top = [unit]*3, [unit]*3
    cuts = iter((19, 4096, 65536, 1 << 24))
    cut = next(cuts)
    bits = 0

    def values():
        return [arb(a+b, b-a)/(2*unit) for a, b in zip(bottom, top)]

    for p in small_primes(1 << 24):
        if p > cut:
            yield cut, values()
            cut = next(cuts)
        if p > 19:
            bits += p.bit_length()
        for i, (den, sign) in enumerate(((p, int(p > 19)),
                                         (p, chi(p) if p > 3 else 0),
                                         (p*p, 1))):
            bottom[i] = bottom[i]*(den-sign)//den
            top[i] = (top[i]*(den-sign)+den-1)//den
    assert bits < 24_700_000 and cut == 1 << 24
    yield cut, values()


def bounds():
    with redirect_stdout(StringIO()):
        _, _, low, high, _, _, loss = primary()
    assert loss < TWO**-53
    lattice_bounds()
    err = arb(1, TWO**-100)
    print("Screen, relative yield all/primitive, primitive probability, 50% thresholds")
    for y, (retain, adjust, square) in finite_products():
        lift = arb(12).sqrt()/arb.pi()/adjust*err
        coprime = lift*arb.pi()**2/6*square*err
        assert retain > arb("0.19") and retain/lift > arb("0.19")
        rates = (low/M*coprime/retain*err, high/M*coprime/retain*err)
        medians = [-TWO.log()/(1-p).log() for p in reversed(rates)]
        print(y, lift.str(12), coprime.str(12),
              *[x.str(13) for x in (*rates, *medians)])
        if y == 1 << 24:
            assert arb("1.00000857947") < coprime < arb("1.00000857949")
            direct = (low/M/retain*err, high/M/retain*err)
            for (lower, upper), count in [(rates, 5_386_595), (direct, 5_386_642)]:
                assert (1-upper)**(count-1)-loss > arb("0.5")
                assert (1-lower)**count+loss < arb("0.5")
                print("50% threshold including exceptional draws", count)


if __name__ == "__main__":
    ctx.prec = 192
    exceptions()
    reduced(757, 27)
    reduced(761, 27)
    reduced(2081, 31)
    bounds()
