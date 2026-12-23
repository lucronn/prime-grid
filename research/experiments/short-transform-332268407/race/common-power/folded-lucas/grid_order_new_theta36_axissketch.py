"""Binary strip-discriminant sketches of the two-round 23-bit reply."""
from collections import Counter
from math import gcd, isqrt, prod

import numpy as np
from flint import arb, ctx, fmpz

from grid_order_new_theta36_axisrounds import FACTORS, K_BITS, N, P, Q, SIZE, TWO, W, Z, pack
from grid_order_new_theta36_axisstrip import modulus, rows, strip_points, strip_root
from grid_order_new_theta36_screenyield import prove


def bounds():
    smallest = 2*((N+3+5)//6)
    largest = 2*((N+27+3+5)//6)
    assert (smallest, largest) == (110_730_938, 110_730_948)
    assert 2*SIZE < 2**23 and (largest-smallest)//2+1 <= 2**3
    for m in range(smallest, largest+1, 2):
        assert 1+m//2 < 2**26
        # Parseval over a complete period, then restrict to the actual start run.
        period = 1+2*m-K_BITS
        collision = 1+2+2+46+26+4-m//2
        for bits in (10, 22):
            # D >= M/64, 12*F^2 < 12*M^4*2^(-2*bits)
            norm_loss = 9 if bits == 10 else 3*largest-N
            assert 12*64*2**norm_loss < 2**(2*bits)
            assert 2+2*bits <= 46
            # Failure after the whole-grid union, including conditioning on the wheel.
            risk = period+collision+4+2*bits+23+3+3
            assert risk < -55_147_300
    print("Common and local signed survivor exponents, log2 failure upper",
          largest-27, smallest-15, risk)

    # The exact-probe calculation uses a common modulus at the upper endpoint.
    remaining = K_BITS-largest
    assert remaining-96_805_547 > 1000
    h = arb("0.18216")
    assert arb(W)/prod(p-1 for p in FACTORS)/arb("32.09838475883")-TWO**-1000 > h
    root_bits = (N+27+1)//2
    assert 511*216_697+largest > root_bits
    y_bits = root_bits-largest+2
    hits = 54_900_000+23+y_bits+216_699+3-remaining
    assert hits < -30_000
    single = 2*W*(1+TWO**-492)/(prod(p-1 for p in FACTORS)*remaining*TWO.log()*h)
    print("Log2 exact-probe risk, one, 731 and radius-three conditional upper",
          hits, *(v.str(13) for v in (single, 731*single+TWO**hits,
                                     (2048*single+TWO**hits)/arb("0.5331743"))))


def branch(n, m, v):
    """Expose the signed intercept and the normalized discriminant of one strip."""
    u = strip_root(n-12*v*v, m)
    inv = pow(u+m//2, -1, m)
    a = 12*v*inv % m
    c = ((n-u*u-12*v*v)//(2*m))*inv % m
    previous, e, last, d = m, a, 0, 1
    while e*e > m:
        quotient, residual = divmod(previous, e)
        previous, e = e, residual
        last, d = d, last-quotient*d
    assert (d*a-e) % m == 0 and gcd(d, (d*a-e)//m) == 1
    intercept = (d*u+e*v+m*d*c+m*m//2) % (m*m)-m*m//2
    length = 12*d*d+e*e
    g, rem = divmod(length*n-12*intercept*intercept, m*m)
    assert rem == 0 and (e*u-12*d*v) % m == 0
    assert g % 8 == ((e*u-12*d*v)//m)**2 % 8
    assert d % 2 or g % 8 == 1
    return a, d, e, inv, intercept, g


def all_binary(g):
    if g == 0:
        return True
    valuation = (g & -g).bit_length()-1
    return valuation % 2 == 0 and (g >> valuation) % 8 == 1


def period_check():
    """Check slope multiplicity and frequency grouping at the reduced modulus."""
    q, m = 503, 256
    n = 1+12*q+24*q*97
    slopes = Counter()
    kept = []
    for v in range(1, m//2, 2):
        a, d, e, inv, intercept, g = branch(n, m, v)
        slopes[a] += 1
        if g % 2 and 64*(12*d*d+e*e) >= m:
            beta = 12*q*d*inv % m
            kept.append((intercept, beta))
            for z in (1, 5, m//3, m-1):
                shifted = branch(n+24*q*m*z, m, v)
                assert shifted[:4] == (a, d, e, inv)
                assert (shifted[4]-intercept-m*beta*z) % (m*m) == 0
    assert set(slopes.values()) == {2} and len(kept) >= m//16
    intercepts, frequencies = np.array(kept).T
    positions = np.arange(m)[:, None]
    checks = []
    for h in (1, 3, 8, 19):
        base = np.exp(2j*np.pi*h*intercepts/(m*m))
        spectrum = np.zeros(m, dtype=complex)
        np.add.at(spectrum, h*frequencies % m, base)
        direct = np.exp(2j*np.pi*h*positions*frequencies/m) @ base
        error = abs(float(np.mean(np.abs(direct)**2)-np.sum(np.abs(spectrum)**2)))
        assert error < 1e-8
        checks.append(error)
    print("Slope count, signed-test subset, Parseval max error", len(slopes), len(kept), max(checks))


METHODS = ("binary", "sign", "sign+4", "sign+8", "sign+all", "sample 1/64", "exact")


def entries(q, k, wheel, stride, width):
    legal = [a for a in range(k, 2*k) if gcd(1+12*q+24*q*a, wheel) == 1]
    m = modulus(1+12*q+24*q*(2*k-1+(width-1)*stride))
    assert m % 256 == 0 and stride % wheel == 0 and fmpz(q).is_prime()
    flags = np.zeros((len(METHODS), len(legal), width), dtype=np.uint32)
    proofs = np.zeros((len(legal), width), dtype=bool)
    counts = Counter()
    squares = {k: {a*a % k for a in range(k)} for k in (16, 256)}
    for i, start in enumerate(legal):
        for j in range(width):
            n = 1+12*q+24*q*(start+j*stride)
            assert n < q**3
            direct = rows(n)
            actual = []
            odd = set()
            totals = [0]*len(METHODS)
            for v in range(1, m//2, 2):
                _, _, _, _, _, g = branch(n, m, v)
                if g % 2:
                    odd.add(v)
                totals[0] += g % 8 in (0, 1, 4)
                totals[1] += g >= 0
                totals[2] += g >= 0 and g % 16 in squares[16]
                totals[3] += g >= 0 and g % 256 in squares[256]
                totals[4] += g >= 0 and all_binary(g)
                if g >= 0 and isqrt(g)**2 == g:
                    found = list(strip_points(n, m, v))
                    actual.extend(found)
                    if v < m//128:
                        totals[5] += len(found)
            assert totals[0] == m//4 and sorted(actual) == direct
            assert all(v in odd or v+m//4 in odd for v in range(1, m//4, 2))
            totals[-1] = len(direct)
            counts.update(dict(zip(METHODS, totals, strict=True)))
            counts["odd normalized"] += len(odd)
            flags[:, i, j] = np.array(totals) % 2
            prime = bool(fmpz(n).is_prime())
            assert not prime or len(direct) == 1
            proofs[i, j] = prove(n, [q], 0, 2)
            assert proofs[i, j] == (prime and pow(2, (n-1)//q, n) != 1)
    print("Labels, common M, counts", len(legal)*width, m, dict(counts))
    return flags, proofs


def score(flags, proofs, picks):
    group, width = picks.shape[2], flags.shape[2]
    tags = np.array([pack(Z.pow_mod(i, P*Q)) for i in range(group*width)], dtype=np.uint32)
    assert len(set(tags)) == group*width
    words = {}
    for name, table in zip(METHODS, flags, strict=True):
        marked = table[picks].reshape(len(picks), 2, -1)
        pilot = np.bitwise_xor.reduce(marked[:, 0], axis=1)
        encoded = np.bitwise_xor.reduce(marked[np.arange(len(picks)), 1-pilot]*tags, axis=1)
        wins = np.zeros(len(picks), dtype=bool)
        for index, tag in enumerate(tags):
            hit = np.flatnonzero(encoded == tag)
            row, column = divmod(index, width)
            wins[hit] = proofs[picks[hit, 1-pilot[hit], row], column]
        words[name] = (pilot << 22) | encoded, np.isin(encoded, tags), wins
    target, _, exact = words["exact"]
    print("Rows per group, draws", group, len(picks))
    print("Method, whole-word matches, matches on exact successes, valid addresses, certified")
    for name, (word, valid, wins) in words.items():
        assert np.all(~wins | valid)
        print(name, int((word == target).sum()), int(((word == target) & exact).sum()),
              int(valid.sum()), int(wins.sum()))


def experiment():
    q, wheel, stride, width = 503, 5, 180, 6
    k = ((1 << 20)+24*q-1)//(24*q)
    assert 2*k <= stride < 3*k
    flags, proofs = entries(q, k, wheel, stride, width)
    pairs = np.indices((flags.shape[1],)*2).reshape(2, -1).T[:, :, None]
    score(flags, proofs, pairs)
    rng = np.random.default_rng(36_023)
    score(flags, proofs, rng.integers(flags.shape[1], size=(32_768, 2, 4)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    bounds()
    period_check()
    experiment()
