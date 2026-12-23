"""Upper limits on shifted probes and short binary descriptions of norm points."""

from math import factorial, gcd, isqrt
from random import Random
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mat

from proth_diffusion_fareybudget import LIMIT, local_product
from proth_diffusion_fareypool import FIRST, SIZE, U
from proth_diffusion_fareyshift import M, basis, relation, norm


def ceiling(bits, initial):
    """The marginal assumption and Mertens estimate in fareybudget."""
    y = bits*arb(2).log()
    L = 2*arb.pi()/arb(232).sqrt()
    error = 2400/y+arb(8)/(2**32-1)+arb(4)/LIMIT
    gain = y*L*(arb.const_euler()+error).exp()/initial
    if bits <= 20_000:
        short = arb(1).exp()*(2*y+8)*(L+16/((2*y+7)*arb(1).exp()))
        gain = min(gain, short*(arb(4)/LIMIT).exp()/initial)
    return 12*arb("1.125e-7")*gain


def bound_probes():
    initial = local_product()
    for H in (66, 128, 14064):
        cutoff = 3+isqrt(8*M*H)
        assert 8*M*H < (cutoff-2)**2 and cutoff < M
        bound = ceiling(cutoff, initial)
        print("Height, cutoff, discovery ceiling", H, cutoff, bound.str(12))
        assert bound < arb("0.5")
    assert 2*M+3 < 2**30 and M+1 < 2**29
    for bits in (0, 64, 14000):
        # At most 2^(bits+61) primes across the entire probe family.
        prob = ceiling(bits+128, initial)+arb(2)**(-40)
        print("Catalogue coefficient bits and ceiling", bits, prob.str(12))
    adaptive = ceiling(192, initial)+arb(2)**(-35)
    print("2^100 adaptive queries, ceiling", adaptive.str(12))
    # Compare the small relation norm with the bound on actual exponents.
    rng = Random(2026121759)
    largest = 0
    for t in [0, 1, M//2, M-1, M]+[rng.randrange(M+1) for _ in range(30)]:
        s = FIRST+6*rng.randrange(SIZE)
        row, _ = basis(M, t, 63, 3)
        k, j, residual = row
        assert k*M-j*t == residual
        R = norm(relation(29*s*s, 1, row))
        cost = 63*k+3*j+abs(residual)
        assert cost**2 <= 2*M*66
        assert R > 0 and R.bit_length() <= 2*(1+cost)
        largest = max(largest, R.bit_length())
    print("Largest sampled norm bits from the chosen basis", largest)


def resultant_norm(u, s, J, coefficients):
    """Compute the squared absolute Sylvester determinant in the quadratic ring."""
    k = len(coefficients)-1
    n = J+k
    mat = fmpz_mat(2*n, 2*n)
    for col in range(n):
        if col < k:
            items = [(col, (1, 0)), (col+J, (0, s << u))]
        else:
            items = enumerate(coefficients, col-k)
        for row, (a, b) in items:
            mat[2*row, 2*col] = a
            mat[2*row, 2*col+1] = -58*b
            mat[2*row+1, 2*col] = b
            mat[2*row+1, 2*col+1] = a
    return int(mat.det())


def check_resultant(u, s, J, terms):
    S = s << u
    n = 1+58*S*S
    c = [(0, 0)]*(J+1)
    exponents = []
    size = kmax = 0
    for t, a, b in terms:
        k = (J*t+u//2)//u
        kmax = max(kmax, k)
        exponents.append(J*t-u*k)
        x, y = c[k]
        c[k] = x+(a << t), y+(b << t)
        size += abs(a)+8*abs(b)
    assert min(exponents) <= 0 <= max(exponents)
    raw = resultant_norm(u, s, J, c[:kmax+1])
    shift = u*kmax+min(exponents)
    assert shift >= 0
    reduced, rem = divmod(raw, 1 << (2*shift))
    assert rem == 0
    upper = ((8*s*size)**J << (max(exponents)-min(exponents)))**2
    assert 0 <= reduced <= upper
    value = sum((a+58*S*b) << t for t, a, b in terms)
    d = gcd(n, value)
    assert reduced % d == 0
    if not reduced:
        assert d == n
    return int(d > 1), int(reduced == 0)


def controls():
    rng = Random(2026121760)
    total = hits = zeros = 0
    for u in (9, 13, 17, 27, 64, 127):
        for s in (1, 7, 13):
            assert s % 29
            for J in range(1, 7):
                for count in (2, 3, 5):
                    terms = [(0, 1, 0)]
                    for _ in range(count-1):
                        terms.append((rng.randint(1, u), rng.randint(-7, 7), rng.randint(-5, 5)))
                    hit, zero = check_resultant(u, s, J, terms)
                    total += 1
                    hits += hit
                    zeros += zero
                assert check_resultant(u, s, J, [(0, 1, 0), (u, 0, s)]) == (1, 1)
                total += 1
                hits += 1
                zeros += 1
    print("Resultants, nontrivial gcds, vanishing", total, hits, zeros)


def descriptions():
    last = FIRST+6*(SIZE-1)
    assert 8*last < 2**32 and 29**5 <= last < 29**6
    assert 31*10_715_897 == M and fmpz(10_715_897).is_prime()
    assert all(gcd(M, e) == 1 for e in range(1, 12, 2))
    for terms in range(8, 13):
        height = U//(1 << (2*terms-1))
        print("Terms, maximum log2 coefficient sum certified", terms, height-32)
    for rank in range(1, 7):
        product = U//(64*factorial(rank+1)*(1 << (rank+1)))
        print("Box rank, maximum product of step counts at H=64", rank, product)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    controls()
    descriptions()
    bound_probes()
    print("Internal CPU", process_time()-start)
