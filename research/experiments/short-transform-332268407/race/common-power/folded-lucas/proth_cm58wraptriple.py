"""Exclude short products of common progression terms at the target exponent."""

from math import isqrt, prod
from time import process_time

from flint import arb, ctx

M = 332_192_807
L = M+63
MAX_R = isqrt(L-1)
FIRST_LARGE = 4909
SCALE = 1 << 96
GRID = 1024
EPSILON_DEN = 1 << 64


def ceil_div(x, y):
    return -(-x//y)


def pair_controls():
    """Rule out the remaining scaled sums for pairs near the square root."""
    first = 83_048_214
    assert (M+63)//2 == 166_096_435 and (L+3)//4 == 83_048_218
    assert L//2+1-2*first == 8 and 83_048_218+1-first == 5
    assert 4**6 > 256+32*2**6
    inert = (5, 7, 23, 97, 3499)
    for p in inert:
        assert all(p % d for d in range(2, isqrt(p)+1))
        assert pow(-58, (p-1)//2, p) == p-1
    squares = {d*d % 29 for d in range(29)}
    squares_2 = {d*d % 4096 for d in range(4096)}
    checked = 0
    survivors = []
    for h in range(6):
        b = first+h
        assert min(2*b-2, M-2*b) > 83_048_218+6
        for k in range(1, (256+32*2**h)//4**h+1):
            for eta in (-1, 1):
                checked += 1
                odd = k
                while odd % 4 == 0:
                    odd //= 4
                assert ((odd-eta) % 8 == 0) == (eta*k % 4096 in squares_2)
                if (k-eta) % 3 or (odd-eta) % 8:
                    continue
                if eta == 1 and isqrt(k)**2 == k:
                    continue
                if k*(eta+k*pow(2, 2*b-2, 29)) % 29 not in squares:
                    continue
                for p in inert:
                    value = k*(eta+k*pow(2, 2*b-2, p*p))
                    if value % p == 0 and value % (p*p):
                        survivors.append((h, eta*k, p))
                        break
                else:
                    raise AssertionError((b, k, eta))
    print("Signed pair cases, inert witnesses (h, signed k, prime)", checked, survivors)


def power_brackets():
    """Integer brackets for SCALE * 2^(k/GRID) via positive square roots."""
    low = high = 2*SCALE
    for _ in range(GRID.bit_length()-1):
        low = isqrt(low*SCALE)
        high = isqrt(high*SCALE)+1
    lower = [SCALE]
    upper = [SCALE]
    for _ in range(GRID):
        lower.append(lower[-1]*low//SCALE)
        upper.append(ceil_div(upper[-1]*high, SCALE))
    assert lower[-1] <= 2*SCALE <= upper[-1]
    return lower, upper


def candidate_range(r, start, brackets):
    """Enclose k = T/2^(2*start) from 2^27 < (T/r)^r / 2^M < 2^64."""
    lower, upper = brackets
    a, b = divmod(M+27, r)
    c, d = divmod(M+64, r)
    left = r*lower[b*GRID//r]
    right = r*upper[ceil_div(d*GRID, r)]
    # Use directed integer shifts even if the scale exponent is negative.
    left = left << (a-2*start) if a >= 2*start else left >> (2*start-a)
    right = right << (c-2*start) if c >= 2*start else ceil_div(right, 1 << (2*start-c))
    return range(left//SCALE+1, ceil_div(right, SCALE))


def short_power(x, r):
    """Enclose x^r between lo*2^shift and hi*2^shift, keeping 160-bit mantissas."""
    lo = hi = 1
    shift = 0
    for digit in bin(r)[2:]:
        factor = x if digit == "1" else 1
        lo *= lo*factor
        hi *= hi*factor
        drop = max(0, hi.bit_length()-160)
        lo >>= drop
        hi = ceil_div(hi, 1 << drop)
        shift = 2*shift+drop
    return lo, hi, shift


def verify_large(r, start, brackets):
    candidates = candidate_range(r, start, brackets)
    if not candidates:
        return 0, 0
    low_r, high_r, shift_r = short_power(r, r)
    checks = 0
    for k in candidates:
        low_k, high_k, shift_k = short_power(k, r)
        shift = 2*r*start-M+shift_k-shift_r
        left = low_k << max(0, shift)
        left_den = high_r << max(0, -shift)
        right = high_k << max(0, shift)
        right_den = low_r << max(0, -shift)
        # No integer is within 2^-64 of this entire interval.
        floor = left//left_den
        assert (left-floor*left_den)*EPSILON_DEN > left_den
        assert ((floor+1)*right_den-right)*EPSILON_DEN > right_den
        if (r+k) % 251 == 0:
            # Independent check by cross-multiplying the untruncated powers.
            e = 2*r*start-M
            num = k**r << max(0, e)
            den = r**r << max(0, -e)
            assert left*den <= num*left_den and right*den >= num*right_den
            checks += 1
    return len(candidates), checks


def target():
    assert 2**28 < 29*3073**2 < 29*(3073+6*(2**26-1))**2 < 2**63
    assert 29**13 > 2**63 and all(M % r for r in range(2, 13))
    brackets = power_brackets()
    cases = controls = active = 0
    worst_error = -M
    thresholds = []
    signed = []
    for r in range(3, MAX_R+1):
        v = (r & -r).bit_length()-1
        w = (r-1).bit_length()
        ell = ceil_div(L, r)
        d = ceil_div(L, r*r)
        cap = (ell+w+2)//2
        c = (r-2)*ell+1+(r+2)*w
        start = ceil_div(c+2*v+2*d, 2*r-2)
        assert M-v > ell and 2*ell < M and 2 <= start <= cap
        assert w+v+d <= cap and cap+v+d+w+2 <= ell
        assert 2*r*start >= c+max(ell, 2*(start+v+d))
        worst = max(ell, 2*(cap+v+d))
        if r < FIRST_LARGE:
            assert M+r*v >= c+worst
        else:
            error = (r-2)*ell+1+2*w+worst-M
            worst_error = max(worst_error, error)
            assert error <= -64
            count, checked = verify_large(r, start, brackets)
            cases += count
            active += bool(count)
            controls += checked
        thresholds.append((start+v, r))
        if r % 2 == 0:
            signed.append((start, r))
        if r in (3, 4, 5, 6, 8, 16, 64, 1024, 4908, 4909, MAX_R):
            print("Arity, first excluded j, coarse cap", r, start+v, cap+v)
    print("Maximum thresholds, all and even", max(thresholds),
          max(row for row in thresholds if row[1] % 2 == 0))
    print("Maximum threshold for minus-one progressions", max(signed))
    print("Large arities with candidates, candidates, exact controls, error exponent",
          active, cases, controls, worst_error)


def reduced_controls():
    """Check bounds on actual small products and independently reconstruct the offsets."""
    count = 0
    for r in range(3, 11):
        v = (r & -r).bit_length()-1
        for eta in ((1,) if r % 2 else (-1, 1)):
            for b in range(3, 8):
                j = b+v
                step = 1 << j
                base = (1 << (r*j+2))+(1 << b)+eta
                offsets = [(7*i+1) % step for i in range(r-1)]
                offsets.append((-sum(offsets)-(r >> v)) % (1 << max(0, b-v)))
                factors = [base+step*h for h in offsets]
                n = prod(factors)
                total = sum(factors)-r*eta
                height = ((n-1) & -(n-1)).bit_length()-1
                gap = max(factors)-min(factors)
                x = 1 << ceil_div(n.bit_length(), r)
                assert height >= 2*b and total % (1 << (2*b)) == 0
                assert 4*r*gap < x
                residual = abs(total**r-r**r*(n-1))
                assert residual % (1 << min(2*r*b, height+r*v)) == 0
                assert residual < 2*r**(r+2)*x**(r-2)*max(x, gap*gap)
                coefficients = [1]
                for h in offsets:
                    coefficients = [a+h*c for a, c in
                                    zip(coefficients+[0], [0]+coefficients, strict=True)]
                assert step**r < base
                current = n
                for t in range(r, 0, -1):
                    e = current*pow(step, -t, base) % base
                    assert e == coefficients[t]
                    current = (current-step**t*e)//base
                assert current == 1
                count += 1
    print("Reduced factor and extraction checks", count)


def independent():
    """Recheck all large arities by ball arithmetic without the dyadic lookup table."""
    ctx.threads = 1
    ctx.prec = 160
    log_two = arb(2).log()
    tolerance = arb(1)/EPSILON_DEN
    count = 0
    for r in range(FIRST_LARGE, MAX_R+1):
        v = (r & -r).bit_length()-1
        w = (r-1).bit_length()
        ell = (L+r-1)//r
        d = (L+r*r-1)//(r*r)
        start = ((r-2)*ell+(r+2)*w+2*(r-1+v+d))//(2*r-2)
        scale = 2*start*r-M
        bounds = []
        for e in (27, 64):
            # Strict endpoint comparisons also work when the endpoint is integral.
            power, rem = divmod(e-scale, r)
            if rem == 0:
                quotient, remainder = divmod(r << max(power, 0), 1 << max(-power, 0))
                bounds.append(quotient+int(e == 27 or remainder != 0))
            else:
                endpoint = r*((e-scale)*log_two/r).exp()
                bounds.append(int(endpoint.floor().unique_fmpz())+1)
        for k in range(*bounds):
            value = (arb(k)/r)**r * arb(2)**scale
            floor = int(value.floor().unique_fmpz())
            assert value-floor > tolerance and (floor+1)-value > tolerance
            count += 1
    print("Independent exact-range candidates", count)


if __name__ == "__main__":
    start_time = process_time()
    pair_controls()
    reduced_controls()
    target()
    independent()
    print("CPU seconds", process_time()-start_time)
