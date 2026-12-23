"""Eight adaptive binary form tests on the fixed Proth pool."""
from collections import Counter
from itertools import product
from math import exp, gcd, isqrt, log1p, prod
from time import process_time

from flint import fmpz

from proth_diffusion_cm import cm_mask
from proth_diffusion_filter import ELIGIBLE, PROOF, SETUP, YEAR
from proth_eta import COUNT, EXPONENT
from proth_eta_band import selected
from proth_eta_band31 import current_mask
from proth_eta_band34 import records
from proth_rough import GAMMA, harmonic_bounds


BASE = (5, 7, 11, 13, 19, 17)
EXTRA = 23
SMALL = (*BASE, EXTRA)
WHEEL = prod(SMALL)
SQUARES = {p: {j*j % p for j in range(1, p)} for p in SMALL}


def reduced(d):
    """All reduced primitive forms of the fundamental discriminant, up to y -> -y."""
    delta = d if d % 4 == 3 else 4*d
    for a in range(1, isqrt(delta//3)+1):
        for b in range(a+1):
            c, r = divmod(delta+b*b, 4*a)
            if r or c < a or gcd(a, b, c) > 1:
                continue
            if any((a*x*x+b*x*y+c*y*y) % 24 == 17
                   for x, y in product(range(24), repeat=2)):
                yield a, b, c


FORMS = {d: tuple(reduced(d)) for d in (1, 2, *SMALL, *(3*p for p in SMALL))}


def adjustments(limit):
    """Only k with squarefree part supported on 2 and BASE can need a switch."""
    out = {}
    for mask in range(1, 1 << len(BASE)):
        active = [p for j, p in enumerate(BASE) if (mask >> j) & 1]
        d = prod(active)
        if d % 3 == 1:
            d *= 2
        for j in range(1, isqrt(limit//d)+1):
            if j % 3:
                out[d*j*j] = max(active)
    return out


def panel(k, shifts, swap):
    yield 1
    yield 2
    for p in BASE:
        if p == swap:
            p = EXTRA
        residue = (1+shifts[p]*k) % p
        assert residue
        yield p if residue in SQUARES[p] else 3*p


def split_depth(k, q, shifts, swap):
    """Fast reciprocity check on an already known prime divisor."""
    if q % 4 != 1:
        return 0
    if q % 8 != 1:
        return 1
    for depth, p in enumerate(BASE, 2):
        if p == swap:
            p = EXTRA
        negative = (1+shifts[p]*k) % p not in SQUARES[p]
        if (q % p not in SQUARES[p]) != (negative and q % 3 == 2):
            return depth
    return 8


def local_depth(k, q, shifts, swap):
    for depth, d in enumerate(panel(k, shifts, swap)):
        if pow(-d, (q-1)//2, q) != 1:
            return depth
    return 8


def counts(histogram):
    return [sum(histogram[d:]) for d in range(len(histogram))]


def archive():
    shifts = {p: pow(2, EXPONENT, p) for p in SMALL}
    exceptions = adjustments(3*COUNT-1)
    live = cm_mask()
    assert int.from_bytes(live, "little").bit_count() == ELIGIBLE
    assert not any(selected(live, 2*j*j//3)
                   for j in range(1, isqrt((3*COUNT-1)//2)+1) if j % 3)
    swaps = Counter(p for k, p in exceptions.items() if selected(live, k//3))
    print("live switches", sum(swaps.values()), sorted(swaps.items()))
    del live

    prior = current_mask()
    factor_hist = [0]*9
    by_label = {}
    failed_mod64 = bytearray(COUNT//8)
    previous = 0
    overlap = 0
    checked = 0
    for i, (t, q) in enumerate(records()):
        if not selected(prior, t):
            continue
        k = 2+3*t
        swap = exceptions.get(k)
        depth = split_depth(k, q, shifts, swap)
        if depth == 8 or i % 173 == 0 or swap is not None:
            assert (1+k*pow(2, EXPONENT, q)) % q == 0
            assert depth == local_depth(k, q, shifts, swap)
            checked += 1
        factor_hist[depth] += 1
        by_label[t] = min(by_label.get(t, 8), depth)
        if q % 64 == 1:
            previous += 1
            overlap += depth == 8
        else:
            failed_mod64[t//8] |= 1 << (t % 8)
    label_hist = Counter(by_label.values())
    assert len(by_label) == 463_838 and sum(factor_hist) == 167_194+161_818+156_544
    print("archive individual factors", counts(factor_hist))
    print("archive distinct labels", counts([label_hist[i] for i in range(9)]))
    clean = [t for t in by_label if not selected(failed_mod64, t)]
    print("mod 64 and joint, factors", previous, overlap,
          "labels", len(clean), sum(by_label[t] == 8 for t in clean))
    print("independent power checks", checked)


def represented(d, p, q=1):
    """Recover a representation from a known prime or a factored control."""
    n = p*q
    delta = d if d % 4 == 3 else 4*d
    b = int(fmpz(-delta).sqrtmod(p))
    if q > 1:
        v = int(fmpz(-delta).sqrtmod(q))
        b += p*((v-b)*pow(p, -1, q) % q)
    if (b-delta) % 2:
        b += n
    a, c = n, (b*b+delta)//(4*n)
    x, y = 1, 0
    while True:
        step = (b+a)//(2*a)
        x += step*y
        b, c = b-2*a*step, c-step*b+a*step*step
        if a <= c:
            break
        a, c = c, a
        x, y = y, x
    if b < 0:
        b, y = -b, -y
    assert (a, b, c) in FORMS[d]
    assert gcd(x, y) == 1 and a*x*x+b*x*y+c*y*y == n
    return (a, b, c), (x, y)


def composite_control():
    m, k = 21, 1_143_068
    p, q = 87_481, 27_402_377
    n = 1+(k << m)
    assert p*q == n and fmpz(p).is_prime() and fmpz(q).is_prime()
    assert k not in adjustments(k) and pow(3, (n-1)//2, n) != n-1
    shifts = {prime: pow(2, m, prime) for prime in SMALL}
    forms = tuple(panel(k, shifts, None))
    print("composite control", n, forms, [represented(d, p, q)[1] for d in forms])


def model():
    u = (EXPONENT+28)/34
    p = exp(GAMMA)/u
    means = []
    for j in range(1, 9):
        _, hi = harmonic_bounds(u, 2.0**-j)
        means.append(ELIGIBLE*p*hi)
    # One final attempt plus an independent repeat. Conservative caps for
    # the number of calls at each level. Use binomial Chernoff bounds.
    caps = [ELIGIBLE, 2750, 100, 32, 22, 18, 16, 16]
    failure = 0.0
    for mean, cap in zip(means, caps[1:]):
        r = cap+1
        failure += exp(r-mean)*(mean/r)**r
    no_prime = exp(ELIGIBLE*log1p(-p))
    composite_mean = means[-1]-ELIGIBLE*p
    lower = 1-no_prime-composite_mean-failure
    budget = YEAR-SETUP-2*PROOF
    prices = [4, 900, 10_000, 24_000, 32_000, 40_000, 45_000, 55_000]
    total = sum(n*t for n, t in zip(caps, prices))
    assert total < budget and lower > .5
    print("modeled stage means", [round(x, 8) for x in means])
    print("no-prime probability", no_prime, "composite mean", composite_mean,
          "cap loss", failure, "event lower", lower)
    print("stage caps", caps, "prices", prices, "total", total, "budget", budget)


if __name__ == "__main__":
    assert sum(map(len, FORMS.values())) == 18
    assert max(c for fs in FORMS.values() for a, b, c in fs) == 29
    print("forms", sorted(FORMS.items()))
    composite_control()
    model()
    before = process_time()
    archive()
    print("archive CPU seconds", round(process_time()-before, 4))
