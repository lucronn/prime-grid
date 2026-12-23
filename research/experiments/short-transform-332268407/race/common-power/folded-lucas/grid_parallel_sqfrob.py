"""Frobenius trace identity, irreducible factors and sparse-denominator checks."""
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fq_default_ctx, fq_default_poly_ctx, nmod_mat, nmod_poly


def powers(base,count,n):
    x = 1
    for _ in range(count):
        yield x
        x = (base*x)%n


def factor_controls():
    """Factor the geometric polynomial over the actual base and extension fields."""
    total = cases = 0
    for n in (37,73,97,157,193):
        factors = nmod_poly([1]*n,5).factor()[1]
        assert len(factors) == 1 and factors[0][0].degree() == n-1
        m = (n-1)//12
        root = pow(5,m,n)
        for s in range(2,m+1):
            if m%s:
                continue
            t = (n-1)//s
            field = fq_default_ctx(5,s,"a")
            poly_ring = fq_default_poly_ctx(field)
            factors = poly_ring([1]*n).factor()[1]
            assert len(factors) == s
            q = pow(5,s,n)
            direct = list(powers(q,t,n))
            folded = [(i*j)%n for i in powers(q,t//12,n) for j in powers(root,12,n)]
            assert sorted(direct) == sorted(folded)
            support = set(direct)
            period = poly_ring([int(i in support) for i in range(n)])
            for factor,multiplicity in factors:
                assert multiplicity == 1 and factor.degree() == t
                trace = -factor[t-1]
                assert period % factor == poly_ring([trace])
                rows = [[int(v) for v in trace.frobenius(i).to_list()] for i in range(s)]
                assert nmod_mat(rows,5).rank() == s
            total += len(factors)
            cases += 1
    print("Extension cases and checked factors",cases,total)


def histogram(indices,n):
    return (np.bincount(indices,minlength=n)%5).astype(np.uint8)


def traces(U):
    n = 1+36*U**4
    s = U//2
    k = 6*U**3
    t = 12*k
    q = pow(5,s,n)
    I = 6*U*U
    sign = 1 if U%5 == 3 else -1
    root = (sign*3*U*(I-1)-I)*pow(2,-1,n)%n
    assert t*s == n-1 and pow(root,6,n) == n-1
    steps = np.fromiter(powers(q,t,n),dtype=np.int64,count=t)
    trace = histogram(steps,n)
    folded = np.concatenate([(steps[:k]*j)%n for j in powers(root,12,n)])
    quotient = histogram(folded,n)
    rotated = histogram((root*steps)%n,n)
    prime = bool(fmpz(n).is_prime())
    assert np.array_equal(trace,quotient) == prime
    assert trace[root] == int(prime)
    assert np.array_equal(trace,rotated) == prime
    assert int(trace.sum())%5 == int(quotient.sum())%5 == t%5
    if prime:
        assert len(np.unique(steps)) == t
    else:
        assert not np.any((rotated != 0) & (trace != 0))
    print("U, N, [X^L]A, weights A, B, A-B",U,n,int(trace[root]),
          np.count_nonzero(trace),np.count_nonzero(quotient),np.count_nonzero(trace!=quotient))
    return trace


def rational_control(U,trace):
    """For U=12, check every shift class and nonzero coefficient in a binomial."""
    n = len(trace)
    assert U//5 == 2 and n == 36*U**4+1
    t = 72*U**3
    minimum = n
    overlaps = []
    for c in powers(5,U//2,n):
        shifted = np.roll(trace,c)
        overlap = int((trace & shifted).sum())
        assert overlap < 151*U*U
        overlaps.append(overlap)
        for coefficient in range(1,5):
            raw = (trace+coefficient*shifted)%5
            # Subtract any constant multiple of 1+X+...+X^(N-1).
            weight = int(n-np.bincount(raw,minlength=5).max())
            assert weight >= t
            minimum = min(minimum,weight)
    print("Overlap counts by coset, minimum numerator support",overlaps,minimum)


def bounds():
    h = 83_048_203
    log2 = arb(2).log()
    denominator = h-arb(5).log()/log2
    numerator = 3*h+arb(36).log()/log2
    quotient = 4*h+arb(3).log()/log2
    assert denominator > 83_048_200 and numerator > 249_144_614
    assert quotient > 332_192_813
    print("Lower log2 bounds for denominator, numerator and quotient degree",
          denominator,numerator,quotient)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.threads = 1
    ctx.prec = 100
    start = process_time()
    factor_controls()
    prime_trace = traces(12)
    rational_control(12,prime_trace)
    traces(18)
    bounds()
    print("CPU seconds",round(process_time()-start,4))
