"""One projected logarithmic derivative via a graph of short complementary products."""

from itertools import permutations
from math import factorial, gcd, isqrt
from time import process_time

from flint import acb, arb, ctx, fmpz

from proth_cm58wraplogspiral import EXPONENT, POWER, S, STOP, WIDE, decode, proth
from proth_cm58wraplogtrace import unit_grid


def graph(m, cap):
    """Reconstruct every ordered triple u v w = a mod D below cap."""
    d, a = 3 << m, 1+(2 << m)
    vertices = set()
    triples = set()
    probes = trial = 0
    for small in range(1, min(d, isqrt(cap-1)+1), 2):
        if small % 3 == 0:
            continue
        probes += 1
        big = a*pow(small, -1, d) % d
        if small > big or small*big >= cap:
            continue
        vertices.update((small, big))
        for residue, other in ((small, big), (big, small)):
            # A product of the two smallest entries is < cap^(2/3).
            # At reduced sizes that product can wrap past d.
            t = residue
            while t**3 < cap**2 and t*other < cap:
                for u in range(1, isqrt(t)+1, 2):
                    trial += 1
                    if t % u == 0 and t//u < d:
                        triples.update(permutations((u, t//u, other)))
                t += d
    index = {r: j for j, r in enumerate(sorted(vertices))}
    edges = []
    for u, v, w in sorted(triples):
        assert u*v*w % d == a and u*v*w < cap
        edges.append((index[u], index[v], index[u*v % d]))
    assert len(set(edges)) == len(edges)
    return index, edges, probes, trial


def validate_graph(m, cap, index, edges):
    """Independent quadratic control. Infer the last factor from the two inputs."""
    d, a = 3 << m, 1+(2 << m)
    want = set()
    for x in range(1, d, 2):
        if x % 3 == 0:
            continue
        partner = a*pow(x, -1, d) % d
        assert (x in index) == (x*partner < cap)
        if x not in index:
            continue
        for y in index:
            z = partner*pow(y, -1, d) % d
            if x*y*z < cap:
                want.add((index[x], index[y], index[x*y % d]))
    assert want == set(edges)


def product(x, y, edges):
    out = [acb(0)]*len(x)
    for i, j, k in edges:
        if not x[i].is_zero() and not y[j].is_zero():
            out[k] = (out[k]+x[i]*y[j]).mid()
    return out


def sparse(m, size, depth, index, edges):
    """V times the geometric inverse of 1+U. Retain the chosen parentheses."""
    d, a = 3 << m, 1+(2 << m)
    small = factorial(size)
    log_d = arb(d).log()
    power = [acb(0)]*len(index)
    state = [acb(0)]*len(index)
    for r, j in index.items():
        if r > 1 and gcd(r, small) == 1:
            value = (acb(r)**(-S)).mid()
            power[j] = -value
            state[j] = (value*arb(r).log()/log_d).mid()
    for k in range(depth):
        extra = product(state, power, edges)
        state = [(x+y).mid() for x, y in zip(state, extra)]
        if k+1 < depth:
            power = product(power, power, edges)
    return (acb(d)**S)*state[index[a]]


def full(m, size):
    """Independent, unpruned transform of the rational function V/(1+U)."""
    d, q = 3 << m, 1 << m
    small = factorial(size)
    log_d = arb(d).log()
    grid = unit_grid(q).tolist()
    weights = {n: acb(n)**(-S) for n in range(1, d, 2) if gcd(n, small) == 1}
    total = acb(0)
    for sign in (1, -1):
        for tag in (1, -1):
            a, v = [acb(0)]*(q//4), [acb(0)]*(q//4)
            for t, plane in enumerate(grid):
                for s, row in enumerate(plane):
                    for j, n in enumerate(row):
                        if n in weights:
                            h = tag**t * sign**s * weights[n]
                            a[j] += h
                            v[j] += h*arb(n).log()/log_d
            total += tag*sum(x/y for x, y in zip(acb.dft(v), acb.dft(a)))
    return (acb(d)**S)*total/q


def reference_terms(m, size, stop):
    """Check against the Dirichlet coefficients themselves on larger controls."""
    d, a = 3 << m, 1+(2 << m)
    limit = 64*stop
    assert limit < d and arb(d)**2*arb(stop)**POWER/(8*arb(limit)**18) < arb(2)**-28
    primorial = factorial(size)
    total = acb(0)
    for i in range(limit):
        n = a+i*d
        if gcd(primorial, n) > 1:
            continue
        factors = fmpz(n).factor()
        coeff = int(len(factors) == 1)
        if i:
            coeff -= 1
            for p, _ in factors:
                if p <= i:
                    coeff += 1
            assert i < size**2
        if coeff:
            total += coeff*(acb(d)/n)**S*arb(n).log()/arb(d).log()
    return total


def trial(m, size, stop):
    d, a = 3 << m, 1+(2 << m)
    # Use the norm at 2 on the small examples. Require error < 2^-26.
    bits = (POWER*(d*stop).bit_length()+26+POWER-3)//(POWER-2)
    cap = 1 << bits
    assert cap < d*d
    depth = 1
    while (size+1)**(1 << depth) < cap:
        depth += 1
    before = process_time()
    index, edges, probes, trial_divisions = graph(m, cap)
    built = process_time()
    with ctx.workprec(192):
        approx = sparse(m, size, depth, index, edges)
    done = process_time()
    if m <= 9:
        validate_graph(m, cap, index, edges)
    with ctx.workprec(POWER*(m+size.bit_length()+8)+120):
        start = process_time()
        reference = full(m, size) if m <= 13 else reference_terms(m, size, stop)
        elapsed = process_time()-start
        err = abs(approx-reference)*arb(stop)**POWER
        assert err < arb(2)**-26
        small = factorial(size)
        log_d = arb(d).log()
        ns = [a+i*d for i in range(size)]
        correction = sum((acb(d)/n)**S*arb(n).log()/log_d for n in ns[1:] if gcd(n, small) == 1)
        total = approx+correction
        # On reduced exponents solve for the factor log(n)/log(D) explicitly.
        y = -abs(total).log()/POWER
        for _ in range(12):
            y = ((1+y/log_d).log()-abs(total).log())/POWER
        found, location = decode(total/(1+y/log_d), arb(a)/d)
        compare = process_time()
        for _ in range(100):
            expected = next(i for i, n in enumerate(ns) if proth(n))
        direct = (process_time()-compare)/100
        assert expected == next(i for i, n in enumerate(ns) if fmpz(n).is_prime())
        assert expected < stop
        print("m, cap bits, high limit, probes, trial divisions, vertices, edges, products",
              m, bits, stop, probes, trial_divisions, len(index), len(edges), 2*depth-1)
        print("First, decoded, location, scaled difference", expected, found, location, float(err))
        print("CPU ms graph, products, reference, Proth", *(round(t*1000, 5)
              for t in (built-before, done-built, elapsed, direct)))
        return expected == found


def limits():
    # R = 9/8, 20-R = 151/8. Work with exponents throughout.
    m = EXPONENT
    height = (8*(POWER*(m+28)+48)+150)//151
    assert STOP*3 < 1 << 28 and 3*height < 4*m
    assert 151*height >= 8*(POWER*(m+28)+48)
    assert 28*(1 << 24) > height and 28*(1 << 23) < height
    ratio = 8*arb(WIDE)**(-arb(1)/8)
    assert ratio < arb("0.708") and ratio/(1-ratio) < 3
    # The square of the divisor-count bound also bounds ordered triples.
    # Use e+1 <= 2^e <= p^(e/20) when p exceeds 2^20.
    small = 1 << 20
    flags = bytearray([1])*(small+1)
    for p in range(2, isqrt(small)+1):
        if flags[p]:
            flags[p*p::p] = bytes(1+(small-p*p)//p)
    prime_count = sum(flags)-2
    assert prime_count == 82_025
    tau = prime_count*height.bit_length()+(height+19)//20
    span = height-m
    vertices, triples = span+tau, span+2*tau
    # Every oriented pair t, other makes at most 2^(height/3) trial steps
    # if t can be a product of the two smallest factors in a triple.
    build = vertices+(height+2)//3+1
    assert build < height//2 and triples+6 < height//2
    print("Cap exponent, probes, vertices, edges, trial work, 47 products (log2 upper bounds)",
          height, (height+1)//2, vertices, triples, build, triples+6)
    ln_d = m*arb(2).log()+arb(3).log()
    variation = 2*arb(WIDE).log()/ln_d
    outside = (1+arb(POWER-1).zeta())*(arb(1)/WIDE**(2*(POWER-1))
                    + arb(1)/((POWER-2)*WIDE**(2*(POWER-2))))*arb(STOP)**POWER
    assert variation < arb("1.7e-7") and outside < arb(2)**-450
    error = (arb(5)/4*(arb(2)/3)**POWER + arb("0.000220"))*(1+variation)+variation+arb(2)**-23
    assert error < arb("0.000597")
    print("Relative error bound with derivative", float(error))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    limits()
    results = [trial(*args) for args in ((7, 16, 2), (9, 32, 8), (11, 64, 8), (13, 128, 4))]
    results.extend(trial(m, 128, 32) for m in range(15, 32, 2))
    print("Recovered", sum(results), len(results))

