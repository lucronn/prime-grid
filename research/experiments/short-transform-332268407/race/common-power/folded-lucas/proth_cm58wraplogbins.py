"""Exact prime indicators from binary Dirichlet products with rounded ordinary logs."""

from math import comb, isqrt, log2, prod
from time import process_time

from flint import arb, ctx, fmpz

from proth_cm58wraplogtrace import M, proth

LEVELS = 25
WINDOW = 13


def toggle(table, item):
    if item in table:
        table.remove(item)
    else:
        table.add(item)


def table(limit, modulus, bins, power, start):
    """One binary coefficient per residue and log bin. The power is rounded only once."""
    out = set()
    step = 6 if power == 1 else 2
    for n in range(start, limit+1, step):
        if n % 3 == 0:
            continue
        u = n**power
        if u > limit:
            break
        toggle(out, (round(bins*log2(u)), u % modulus))
    return sorted(out)


def multiply(left, right, modulus, cutoff):
    out = set()
    for w, x in left:
        for t, y in right:
            if w+t > cutoff:
                break
            toggle(out, (w+t, x*y % modulus))
    return sorted(out)


def read(product, centers, window=WINDOW):
    return [sum((w+j, r) in product for j in range(-window, window+1)) % 2
            for w, r in centers]


def squarefree_squares(limit, modulus, bins):
    cap = isqrt(limit)
    flags = bytearray([1])*(cap+1)
    for p in range(2, isqrt(cap)+1):
        for d in range(p*p, cap+1, p*p):
            flags[d] = 0
    out = set()
    for d in range(1, cap+1, 2):
        if flags[d] and d % 3:
            toggle(out, (round(bins*log2(d*d)), d*d % modulus))
    return sorted(out)


def solve(m, h, b, bins=None, *, masked=False):
    """Use only the binned factors and the residue classes supplied by the targets."""
    modulus = 1 << (m+b)
    if bins is None:
        bins = (6 if masked else 32) << (h-b)
    labels = [1+(k << m) for k in range(2, 3 << h, 3)]
    limit = labels[-1]
    centers = [(round(bins*log2(n)), n % modulus) for n in labels]
    window = 2 if masked else WINDOW
    cutoff = centers[-1][0] + window
    pos = table(limit, modulus, bins, 1, 1)
    neg = table(limit, modulus, bins, 1, 5)
    product = multiply(pos, neg, modulus, cutoff)
    pairs = read(set(product), centers, window)
    if masked:
        squares = squarefree_squares(limit, modulus, bins)
        product = multiply(product, squares, modulus, cutoff)
        return read(set(product), centers, window), pairs
    for j in range(1, LEVELS):
        power = 1 << j
        if power >= limit.bit_length():  # Every later table consists only of the unit.
            break
        squares = table(limit, modulus, bins, power, 1)
        product = multiply(product, squares, modulus, cutoff)
    return read(set(product), centers), pairs


def reduced():
    cases = [(3, 1), (5, 3), (7, 4), (9, 4), (11, 3)]
    elapsed = coarse = direct = 0
    checks = pair_errors = coarse_errors = 0
    for m, h in cases:
        labels = [1+(k << m) for k in range(2, 3 << h, 3)]
        start = process_time()
        one = solve(m, h, h)
        middle = process_time()
        truth = [int(proth(n)) for n in labels]
        finish = process_time()
        coarse += middle-start
        earlier = process_time()
        outputs = [one] + [solve(m, h, b) for b in range(h)]
        elapsed += middle-start + process_time()-earlier
        assert all(solve(m, h, b, masked=True)[0] == truth for b in range(h+1))
        direct += finish-middle
        assert all(fmpz(n).is_prime() == t for n, t in zip(labels, truth))
        for flags, pairs in outputs:
            assert flags == truth
            checks += len(flags)
            pair_errors += sum(x != y for x, y in zip(pairs, flags))
        flawed, _ = solve(m, h, 0, bins=32)
        coarse_errors += sum(x != y for x, y in zip(flawed, truth))
        flags = one[0]
        q = 1 << m
        root = sum((arb(q)/n)**56 for n, flag in zip(labels, flags) if flag)
        result = (1/root).root(56) - arb(1)/q
        first = (labels[truth.index(1)]-1)//q
        assert abs(result-first) < 1
        print("Exponent, slots, trials, primes, first k and estimated k",
              m, len(flags), len(outputs), sum(flags), first, float(result))
    print("Checks, pair-only errors, coarse errors without additional residues",
          checks, pair_errors, coarse_errors)
    print("CPU ms full tradeoff grid, 32-bin pass and Proth", elapsed*1000, coarse*1000, direct*1000)


def thresholds():
    z = 1 << 28
    first = min((-pow(2, -M, d**16)) % (d**16)
                for d in range(5, 1 << 14, 2) if d % 3)
    assert first > 3*z and (M+30)//14 < 1 << LEVELS
    assert (32*z)*(M+30) + WINDOW < 1 << 63
    for b in range(29):
        ratio = arb(1 << b)/z
        # The exact spacing is strictly larger than this limiting comparison.
        for base, factors, window in ((32, 26, 13), (6, 3, 2)):
            bins = base << (28-b)
            assert 100*(window+1) > 51*(factors+1)
            assert bins*(1+ratio).log()/arb(2).log() - arb("1.02") > 2*window
            assert bins*(1 << b) == base*z
    tail = ((1+arb(2)**-80)/2)**56 * (1+arb(z)/55)
    assert tail + arb(2)**-70 < arb(2)**-33
    print("Small-base bound, tradeoffs, worst relative tail", first, 58, float(tail))


def unbinned():
    """Check exact Dirichlet powers on all negative-tag integers, including prime powers."""
    limit = 4096
    terms = {1}
    for start in (1, 5):
        terms = {n for n in range(1, limit+1) if
                 sum(n % x == 0 and n//x in terms for x in range(start, n+1, 6)) % 2}
    cases = 0
    for e in range(1, 6):
        degree = 1 << e
        if e > 1:
            factors = [u**(degree//2) for u in range(1, isqrt(limit)+1, 2)
                       if u % 3 and u**(degree//2) <= limit]
            terms = {n for n in range(5, limit+1, 6) if
                     sum(n % x == 0 and n//x in terms for x in factors) % 2}
        for n in range(5, limit+1, 6):
            exps = [a for _, a in fmpz(n).factor()]
            count = prod(comb(degree+a-1, a) for a in exps)
            assert count % degree == 0 and (count//degree) % 2 == (n in terms)
            if max(exps) < degree:
                assert (n in terms) == (len(exps) == 1)
            cases += 1
    print("Exact binary expansion checks", cases)


if __name__ == "__main__":
    ctx.prec = 128
    ctx.threads = 1
    start = process_time()
    thresholds()
    unbinned()
    reduced()
    print("CPU seconds", round(process_time()-start, 4))
