"""Signed sphere order certificate. Verify the exponent bounds and reduced cases."""
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from grid_sphere_lucas import candidate, odd_trace
from grid_translate_family import B, R


def threshold(r, b):
    """Minimize s under the two sufficient inequalities, using just bit counts."""
    width = 2*b+4  # log2(8Q)
    if b < 1 or r <= width:
        raise ValueError("The short-order bound requires r >= 2b+5 and b >= 1")
    best = (r, 1)
    k = 1
    while True:
        first = (r+2+width*k)//2
        if first > best[0]:
            break
        second = ((k+2)*r+(k+1)*width)//(2*k+3)+1
        best = min(best, (max(first, second), k))
        k += 1
    s, k = best
    assert 2*s-r >= 1+width*k
    assert (2*s-r-width)*(k+1) > r-s
    return best


def double(trace, steps, n):
    for _ in range(steps):
        trace = (trace*trace-2) % n
    return trace


def verify(r, b, j, trace):
    """An externally supplied trace needs s-2 doublings for this label."""
    s, _ = threshold(r, b)
    n = candidate(r, b, j)
    return double(trace % n, s-2, n) == 0


def divisors(n):
    """All divisors by complete factorization, only on tiny examples."""
    values = [1]
    for p, e in fmpz(n).factor():
        values += [d*int(p)**i for d in values for i in range(1, e+1)]
    assert values[-1] == n
    return values[1:-1]


def check_recurrence(r, b, j, n, divisor, s, steps):
    """Exercise every lift on genuine factorizations below the safe threshold."""
    a, c = (divisor-1) >> s, (n//divisor+1) >> s
    assert ((a << s)+1)*((c << s)-1) == n
    top = (2 << (2*b))-j*j
    h = 1 << (r-s)
    scale = 1 << (2*s-r)
    carry = top*h*h-a*c
    assert carry
    sign = 1 if carry > 0 else -1
    x = a if carry > 0 else c
    d = abs(carry)*scale-2*sign*j
    assert d % 4 == 2 and (a+c) == 2*x+h*d
    previous, current = x, top*h-d*x
    p_before, p = 0, 1
    for i in range(1, steps+1):
        p_next = d*p+top*p_before
        assert (p_next & -p_next) == ((i+1) & -(i+1))
        assert current == (-1)**i * (p_next*x-top*h*p)
        assert h*current == x*previous+(-1)**(i+1)*carry*p
        previous, current = current, top*previous-d*current
        p_before, p = p, p_next
    return sign


def controls(steps):
    tiny = checked = primes = proper = positive = negative = 0
    for b in range(1, 6):
        bound = isqrt(2 << (2*b))
        for r in (*range(2*b+5, 29), 64, 127, 255):
            s, k = threshold(r, b)
            width = 2*b+4
            brute = min((t, i) for t in range(r//2+1, r+1)
                        for i in range(1, r//width+1)
                        if 2*t-r >= 1+width*i and (2*t-r-width)*(i+1) > r-t)
            assert (s, k) == brute
            for j in range(-bound, bound+1):
                if not j % 2 or (1+(j << r)) % 3 == 0:
                    continue
                n = candidate(r, b, j)
                prime = bool(fmpz(n).is_prime())
                odd = (n+1) >> (r+1)
                trace = double(odd_trace(4, odd, n), r+1-s, n)
                assert verify(r, b, j, trace) == prime
                checked += 1
                primes += prime
                if r > 28:
                    continue
                tiny += 1
                factors = divisors(n)
                assert prime == (not factors)
                proper += len(factors)
                for divisor in factors:
                    assert divisor % (1 << s) not in (1, (1 << s)-1)
                    shift = ((divisor-1) & -(divisor-1)).bit_length()-1
                    if 2*shift-r >= 2:
                        sign = check_recurrence(r, b, j, n, divisor, shift, steps)
                        positive += sign > 0
                        negative += sign < 0
    print("Candidates, primes, fully factored labels, proper divisors",
          checked, primes, tiny, proper)
    print("Lift checks on positive and negative carries, steps each",
          positive, negative, steps)


def boundary():
    """An exact-order trace at s=r/2 can occur on a composite."""
    n = candidate(18, 4, 1)
    assert n == 262_657*133_693_951
    trace = 6_771_331_549_964
    assert double(trace, 9-2, n) == 0
    assert not verify(18, 4, 1, trace)
    print("Counterexample at s=9, n and safe threshold", n, threshold(18, 4)[0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    s, k = threshold(R, B)
    width = 2*B+4
    assert (R, B, s, k) == (166_096_393, 27, 83_082_902, 1_196)
    print("s, lifts, supplied trace doublings, previous doublings", s, k, s-2, R-1)
    print("Two inequality margins in bits",
          2*s-R-1-width*k, (2*s-R-width)*(k+1)-(R-s))
    controls(k)
    boundary()
    print("CPU seconds", round(process_time()-started, 4))
