"""Conditional cost of testing successively stronger sets of cubic equations."""
from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpz
from proth_cm58cubic import B, LOGS, MODULI
from proth_cm58strict import floor

N = 13_880_821
RAW = 1 << 26
M = 332_192_870


def first():
    """Bound all four initial lines using six Euler factors at real s > 1."""
    q = 63*232
    scale = 1 << 48
    y = M*arb(2).log()/2
    eps = 1/(6*y)
    total_error = arb(q)/scale+eps*arb(q).log()*(1+arb(q).log())
    signs = [int(fmpz(-58).jacobi(j)) if j % 2 else 0 for j in range(232)]
    bounds = []
    for a, b in ((1, 0), (0, 1), (1, 1), (1, 2)):
        classes = []
        for j in range(q):
            if gcd(j, q) != 1:
                classes.append(None)
            else:
                classes.append((signs[j%232], (a*LOGS[0][j%7]+b*LOGS[1][j%9]) % 3))
        logs = (1+1/eps).log()
        for power, cubic, multiplicity in ((1, 0, 1), (0, 1, 2), (1, 1, 2)):
            x = z = u = v = largest = 0
            for j, c in enumerate(classes):
                if c is None:
                    continue
                sign = c[0]**power
                k = (cubic*c[1]) % 3
                dx = sign*(1, 0, -1)[k]
                dz = sign*(0, 1, -1)[k]
                x += dx*(scale//j)
                z += dz*(scale//j)
                u += dx
                v += dz
                largest = max(largest, u*u+v*v-u*v)
            assert u == v == 0
            bound = arb(x*x+z*z-x*z).sqrt()/scale+total_error+arb(largest).sqrt()/q
            logs += multiplicity*bound.log()
        prefix = sum((arb(2)/p for p in range(5, 65536, 2)
                      if classes[p % q] == (1, 0) and fmpz(p).is_prime()), arb(0))
        nu = logs/3+2*eps*(y+arb(4).log())-prefix+arb(2)/B
        print("First, line normal, prime prefix and mass", (a, b), prefix.str(10), nu.str(10))
        bounds.append(nu)
    return max(bounds)


def envelope(k):
    """One codimension-k subspace. Project onto at most six coordinates for the prefix."""
    dims = k+1
    prefix = min(dims, 6)
    d = prod(MODULI[:prefix])
    phi = prod(6 if q == 9 else q-1 for q in MODULI[:prefix])
    classes = phi//3**(prefix-1)
    assert classes*3**(prefix-1) == phi
    repeats = 2*arb(RAW)*classes*(arb(1)/B**2+arb(1)/(2*d*B))
    repeats = min(repeats, arb("0.251579"))
    # For the first four rows also impose splitting in Q(sqrt(-58)).
    modulus = prod(MODULI[:dims])
    index = 3**k
    if k <= 4:
        modulus *= 232
        index *= 2
    blocks = 0 if k <= 3 else 128 if k == 4 else 64
    low = B+blocks*2*d
    assert low > modulus
    early = sum((arb(2)*classes/(B+2*d*j) for j in range(blocks)), arb(0))
    z, q = arb(low).log(), arb(modulus).log()
    y = M*arb(2).log()/2
    L = ((y-q)/(z-q)).log()
    factor = 4*(1+arb(1)/B)/index
    mass = early+factor*(1/(y-q)+L)
    moment = (z*early+factor*(y/(y-q)+y-z+q*L))/(2*y)
    if k == 1:
        mass = min(mass, first())
    ratio = mass.exp()*(1+(mass+2)*moment)-1
    return mass, moment, ratio, repeats


def plans():
    extra = arb(0)
    for k in range(1, 7):
        nu, moment, ratio, repeats = envelope(k)
        print("k, mass, moment, ratio, repeats", k, *(v.str(10) for v in (nu, moment, ratio, repeats)))
        for trials in range(1, 13):
            lower = floor(trials, ratio, repeats)
            if lower > arb(1)/2:
                seconds = (31_535_000-(trials+1)*2_300_000)/N
                print("Tries, chance percent, total T4 seconds per input",
                      trials, (100*lower).str(9), seconds)
                break
        if k < 6:
            extra += arb("2.2")*(1+ratio)+repeats
    cap = 600_000
    lower = floor(1, ratio, repeats)-extra/cap
    assert lower > arb("0.5")
    print("Expected extra, hard cap, success floor, T4 s per cubic",
          extra.str(11), cap, lower.str(11), 26_935_000/(N+cap))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    plans()
    print("Total CPU", process_time()-start)
