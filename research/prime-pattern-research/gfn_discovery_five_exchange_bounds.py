"""Exact ranges for the five-factor exchange, conditional on the raw square guard.

The uniform argument uses the field endpoints, not a sample of bases.  The
three individual bases below check the selection rule and the narrow exit.
Run with assertions enabled.  All divisions in the certificate are exact.
"""

from fractions import Fraction as F
from math import isqrt, prod

from gfn_aligned_supply import LOW, N
from gfn_half_fold_check import folded_bound, raw_bounds


R = 1 << 32
LIMIT = R//2
K = R//4
M = 1 << 15
ORDER = N//4
COEFFICIENTS = (48, 42, -32, -18, 6)
GUARD = F(995, 1000)
RATIO = 5450


def center(x, q):
    return (x+q//2) % q-q//2


def reduced(bound, q):
    """Absolute bound after a signed Montgomery reduction or rounded product."""
    assert bound+LIMIT*q < 1 << 63
    return (bound+LIMIT*q)//R


def output_limit(q, prefix=False):
    """Propagate both arms of the physical inverse, including the octet join."""
    pad = max(q-K, 2*(K-q))
    for d in range(-2, 2):
        assert -pad <= d*(K-q) < d*(K-q)+K <= q+pad

    def weighted(x):
        return reduced(x*(q//2), q)

    def biased(x):
        return q+pad+(x*(q//2)+R-1)//R

    x = q
    for _ in range(9):
        skip = x+weighted(x)
        x = biased(skip)
        assert max(skip, x) < LIMIT
    raw = raw_bounds(q, folded_bound(x, q), 0xff)
    if prefix:
        # Signed prefix fold after preweighting, as in gfn_skip_divide8.
        assert K < q and pad < q//4
        cap = K//2+2*(q-K)
        assert max(max(raw)+cap, 2*weighted(cap), 3*cap) < LIMIT
    else:
        assert all(y+folded_bound(y, q) < LIMIT for y in raw)

    x = q+2*max(pad, (q+3)//4)
    assert x < LIMIT
    for _ in range(8):
        restore = biased(x)
        x = restore+weighted(restore)
        assert max(restore, x) < LIMIT
    if prefix:
        # Both final arms use a centered weight to undo the prefix scale.
        assert weighted(x) <= 3*q//4
        return 3*q//4
    # The plain T arm rounds to the nearest K before subtracting d*q.
    peak = weighted(x)
    for d in range(-2, 3):
        lo = max(-x, d*K-K//2)
        hi = min(x, d*K+K//2-1)
        if lo <= hi:
            peak = max(peak, abs(lo-d*q), abs(hi-d*q))
    assert peak < q
    return peak


def field_bank():
    primes = [q for q in range(1_103_626_241, 810_024_960, -ORDER)
              if all(q % p for p in range(3, isqrt(q)+1, 2))]
    fixed, star, pool = primes[:5], primes[5], primes[6:]
    assert N == 2**21 and len(pool) == 58
    assert all((q-1) % ORDER == 0 and q % (2*M) == 1 for q in primes)
    assert all((q-1) % (2*N) for q in fixed+[star])
    # The five signed differences define the exceptional row.
    assert [abs(x)*(1 << 18) for x in COEFFICIENTS] == [s-star for s in fixed]
    assert all(x % 2 == 0 for x in COEFFICIENTS)
    # -R² M/(N/8) is a square in each field.  At most one nonsquare
    # factor is needed to make the remaining T cofactor a square.
    nonresidue = {}
    for q in pool+[star]:
        assert pow(-R**2*M*pow(N//8, -1, q), (q-1)//2, q) == 1
        nonresidue[q] = next(k for k in range(2, q) if pow(k, (q-1)//2, q) == q-1)
    assert max(nonresidue.values()) == 13
    return fixed, star, pool, nonresidue


def exceptional_bound(star, u, word):
    # F(x) = x - star*(x >> 30).  Clip every occupied bin, including
    # the two end bins where the input is limited by the two u words.
    extrema = []
    for peak in (u[0]+u[1], u[2]+u[3]):
        assert peak < LIMIT
        values = []
        for d in range(-2, 2):
            lo, hi = max(-peak, d*K), min(peak, (d+1)*K-1)
            if lo <= hi:
                values.extend((lo-d*star, hi-d*star))
        extrema.append((min(values), max(values)))
    (lo, hi), (other_lo, other_hi) = extrema
    total = max(hi-other_lo, other_hi-lo)+u[4]
    assert total == K-1+3*(star-K)+u[4] < LIMIT
    peak = reduced(word+2*total*(star//2), star)
    assert peak < star
    return total, peak


def uniform(fixed, star, pool, nonresidue, u, words):
    largest = prod(pool[:5])
    dmin = (LOW+largest-1)//largest
    dmax = prod(fixed)*star//(RATIO*LOW)
    assert (dmin, dmax) == (344, 663)
    max_k = max(nonresidue.values())
    qmax = max(pool)
    vmax = max(reduced(words[q]+sum(u)*(q//2), q) for q in pool)
    assert all(reduced(words[q]+sum(u)*(q//2), q) < q for q in pool)
    assert max(u)+qmax//2 < LIMIT
    fold, special = exceptional_bound(star, u, words[star])

    # For each theta=A(1)/q, sum (17-ell)||ell*theta|| counts pair
    # distances on the 17 points 0, theta, ..., 16 theta mod 1.  After
    # sorting, each pair occurs once as a forward arc of 1..8 steps.
    # The k-step arcs sum to k and upper bound the shorter distances.
    # Apply this simultaneously to all 25 entries.  The minimum sum of
    # the five integer bounds is no larger than their weighted mean.
    mean = F(sum(range(1, 9)), sum(range(1, 17)))
    assert mean == F(9, 34)
    rot = int(F(5*qmax, 2)+F(5*qmax, R)*(1+sum(u)*mean))
    mass = rot+special
    k_over_s = 16*F(3, 4)*sum(map(abs, COEFFICIENTS))
    lift = GUARD+k_over_s*F(dmax, star)*(1+F(1, LOW))
    alpha = int(M*lift+6*max_k)
    assert alpha < M and lift < 1

    # 1/(d*q_j) = (S0/q_j)/B on rotations.  The separate minima
    # of d and q_j would overestimate the largest slope weight.
    reciprocal = max(F(prod(pool[:4]), LOW), F(1, dmin*star))
    psi = int(F(3*max_k*star*2**48, M)*reciprocal+F(1, 2))
    assert psi+max(vmax, special) < LIMIT
    dot = mass*psi+2**48
    tail = alpha*LIMIT+(dot+65535)//65536
    whole = 3*star//(M*dmin)+1
    assert max(dot, tail) < 1 << 63
    assert alpha*whole+(tail+R-1)//R < LIMIT
    error = F(mass, 2**49)+F(alpha, 2*R)+F(3*star, dmin*(LOW-1))
    assert error < F(1, 2**14)
    h = 3*star//dmin+2

    # A wide s=sum(kappa*v) gives the exact (alpha-s)>>15.  The other
    # products can wrap modulo R because the final delta fits signed 32.
    assert max_k*mass+alpha < M*LIMIT
    delta = int(dmax*(1+F(h, LOW))+F(3*5*max_k*(star-min(pool)), M))
    assert max(vmax, special, delta, h)+max(fixed)//2 < LIMIT
    sent = rot+delta+h
    assert sent < R and max(vmax, special)+2*h < R
    assert all(reduced(sent*(s//2), s) < s for s in fixed)
    assert all(reduced((max(vmax, special)+2*h)*(q//2), q) < q for q in words)
    print("d limits, sum U, max t, fold", dmin, dmax, sum(u), max(words.values()), fold)
    print("max rotation, exceptional, rotation sum, total", vmax, special, rot, mass)
    print("lift, alpha, psi, dot with draw", float(lift), alpha, psi, dot)
    print("projection error, h, delta, S mass", float(error), h, delta, sent)
    return h


def narrow_failure(d, s, qlist, kappas, words):
    """The guarded square of S*X^(N/2) forces a wrong low-word exit at d=662."""
    t = prod(qlist)
    star = qlist[-1]
    base = d*(t//star)
    assert s < base and s*s <= GUARD*s*t
    # All S words vanish, so D=-S at coordinate zero and zero elsewhere.
    v = []
    for q, k in zip(qlist, kappas, strict=True):
        x = center(M*s*pow(k*(t//q), -1, q), q)
        # Every admissible t_j congruent to R*x reduces to this same x.
        assert R*abs(x)+words[q] < LIMIT*q
        assert abs(center(R*x, q)) <= words[q]
        v.append(x)
    total = sum(k*x for k, x in zip(kappas, v, strict=True))
    alpha = center(total+M*((-s) % 2), 2*M)
    assert -M*s == t*alpha-sum(k*x*(t//q) for k, x, q in zip(kappas, v, qlist, strict=True))
    # For a=3 and the 8193/16384 draw all projected h vanish, even
    # with the full projection error.  Thus the signed predecessor is 0.
    assert 3*F(s, base)+F(1, 2**14) < F(8191, 16384)
    z = 3*(star*alpha-total)
    assert z % M == 0 and (alpha, z, z//M, center(z, R)//M) == (-3, -3427368960, -104595, 26477)
    print("d=662 monomial, z, exact delta, narrow delta", z, z//M, center(z, R)//M)


def controls(fixed, star, pool, nonresidue, u, words, h):
    s = prod(fixed)
    cases = (
        (484, (0, 1, 10, 16, 21), 10, 1859061739),
        (538, (2, 3, 5, 15, 35), 9, 1414849175),
        (662, (0, 1, 25, 56, 57), 7, 18105196875),
    )
    for d, indices, expected_ell, expected_z in cases:
        rotation = [pool[i] for i in indices]
        qlist = rotation+[star]
        t = prod(qlist)
        base = d*prod(rotation)
        assert LOW <= base and s*t >= RATIO*base**2
        kappas = [1 if pow(s*(t//q), (q-1)//2, q) == 1 else nonresidue[q] for q in qlist]
        choices = []
        for ell in range(1, 17):
            bounds = []
            for q, k in zip(rotation, kappas[:-1], strict=True):
                row = [center(R*M*ell*c*pow(p*k*(t//q), -1, q), q)
                       for p, c in zip(fixed, COEFFICIENTS, strict=True)]
                num = words[q]+sum(m*abs(x) for m, x in zip(u, row, strict=True))
                bounds.append(reduced(num, q))
            z = M*d*(1+F(h, LOW))+3*sum(
                F(k*(star-q)*x, q) for k, q, x in zip(kappas[:-1], rotation, bounds, strict=True))
            choices.append((sum(bounds), ell, int(z)))
        mass, ell, z = min(choices)
        assert (ell, z) == (expected_ell, expected_z)
        print("d, ell, rotation sum, |z| bound, narrow choices", d, ell, mass, z,
              sum(bound < LIMIT for _, _, bound in choices))
        if d == 662:
            assert all(bound >= LIMIT for _, _, bound in choices)
            narrow_failure(d, s, qlist, kappas, words)
        else:
            assert z < LIMIT


if __name__ == "__main__":
    fixed, star, pool, nonresidue = field_bank()
    u = [output_limit(q, prefix=True) for q in fixed]
    words = {q: output_limit(q) for q in pool+[star]}
    h = uniform(fixed, star, pool, nonresidue, u, words)
    controls(fixed, star, pool, nonresidue, u, words, h)
