"""Check limits on sampling nonzero roots on the shortlift prime grid."""
from collections import Counter
from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_record_level7_predict import pixels
from grid_sphere_shortcount import R, SIZE, Y, small_factors
from grid_sphere_shortlift import DEPTH, TRITS, U, address_prime, setup


def scale():
    """Check bit budgets without constructing large candidates."""
    assert (R, DEPTH, TRITS, U, Y) == (166_096_403, 127, 16, 218_000_000, 110_000_000)
    q = address_prime(U)
    bits = 2*R+4
    max_input = 2**52
    t = 1 << DEPTH
    assert SIZE < 2**23 and 2**28 < bits < max_input
    assert (1 << 11)*3**TRITS*U < 1 << 68
    assert SIZE*2*(bits+1) < max_input
    log_y = arb(Y).log()
    density = arb.const_euler().exp()*(log_y+1/(5*log_y))/3*q/(q-1)
    assert 18*density < 198
    # Using the recorded 158,689,623-bit W from the original grid.
    assert (q-1)/arb(2)**51 > density
    assert 158_689_622+51 == 158_689_673
    assert 2**8 > 198 and R-11-8 == 166_096_384
    assert t*(max_input+1)+1 < bits*2**151
    assert 158_689_673-23-151 == 158_689_499
    assert 166_096_384-23-151 == 166_096_210
    assert t*166_096_100+1 < bits*2**127
    assert 166_096_384-23-127-166_096_100 == 134
    assert 158_689_499-1_000_000-100-100 == 157_689_299
    assert (158_689_499-1_000_000-100)/2-1 > 78_844_698
    assert bits-23-100-100-1_000_000-DEPTH == 331_192_460
    print("Production-bit bounds verified", bits, SIZE, q)


def correlated():
    """One uniform seed, a sequence of maximally correlated repeated squares."""
    prime, t = 65_537, 8
    assert pixels([11, 13, prime]) == {11: 1, 13: 1, prime: 1}
    counts = Counter()
    for seed in range(prime):
        z = pow(seed, t, prime)
        events = []
        for layer in range(13):
            if z == prime-1:
                events.append(layer)
            z = z*z % prime
        assert len(events) <= 1
        counts.update(events)
    assert counts == {layer: t << layer for layer in range(13)}
    print("Shared seed, hits by layer, union", prime, [counts[i] for i in range(13)], counts.total())


def reduced():
    """Exhaust the v coordinate on an actual reduced grid."""
    r, cutoff, last, trits = 36, 7, 14, 3
    depth = 3
    addresses = (11, 13)
    t = 1 << depth
    base, delta = setup(r, cutoff, last, depth, trits, 1, 1, 0)
    assert delta == (1 << (r+11))*3**trits
    period = 35*address_prime(last)
    units = [v for v in range(1, period) if gcd(v, period) == 1]
    assert len(units) == 4704
    primes = []
    for v in units:
        for a in addresses:
            n = base+delta*a*v
            assert n.bit_length() == 2*r+5 and (n-1) % (2*t) == 0
            # Expensive positive control, independent of the rational probe below.
            root = pow(3, (n-1)//(2*t), n)
            prime = bool(fmpz(n).is_prime())
            assert (pow(root, t, n) == n-1) == prime
            if prime:
                primes.append((v, a, n, root))

    # Plant a hit in a single probe shared by all units and both addresses.
    v0, a0, p0, root = primes[0]
    coefficient = ((v0+1)*root-v0*v0-1)*pow(v0, -1, p0) % p0
    fixed = {}
    for a in addresses:
        slope = delta*a
        x = base*base-coefficient*base*slope+slope*slope
        y = slope*(slope-base)
        fixed[a] = x**t+y**t
    hits = Counter()
    for v, a, p, _ in primes:
        x = (v*v+coefficient*v+1)*pow(v+1, -1, p) % p
        hit = pow(x, t, p) == p-1
        assert hit == (fixed[a] % p == 0)
        if hit:
            hits[a] += 1
    limits = {a: (fixed[a].bit_length()-1)//(2*r+4) for a in addresses}
    assert hits[a0] and all(hits[a] <= limits[a] for a in addresses)
    print("Units, prime cells, planted hits, height bounds", len(units), len(primes),
          dict(hits), limits)

    # Check the strongest grouped feedback on a separate, deeper grid.
    depth = 17
    t = 1 << depth
    base, delta = setup(r, cutoff, last, depth, trits, 1, 1, 0)
    totals = Counter()
    for v in units[:128]:
        row = [base+delta*a*v for a in addresses]
        factors = small_factors(row)
        high = [p**e for p, e in factors.items() if (p-1) % (2*t) == 0]
        active = [n for n in row if fmpz(n).is_prime()]
        if sorted(high) != active:
            totals["extra"] += 1
            continue
        product = prod(row)
        shared = v*v+coefficient*v+1
        probes = [shared, shared+1] + [pow(3, (n-1)//(2*t), n) for n in row]
        for x in probes:
            mask = [n for n in active if pow(x, t, n) == n-1]
            assert gcd(pow(x, t, product)+1, product) == prod(mask)
        combined = prod(pow(x, t, product)+1 for x in probes)
        assert gcd(combined, product) == prod(active)
        totals[len(active)] += 1
    assert totals[0] and totals[1]
    print("Grouped controls by prime count", dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    scale()
    correlated()
    reduced()
    print("CPU seconds", process_time()-started)
