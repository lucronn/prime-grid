"""Check the two-thirds divisor-sum criterion and its small-prime boundary cases."""
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz


def cube_floor(n):
    return int(fmpz(n).root(3))


def direct(p, b):
    """Enumerate all sign choices and compare actual divisors with the Euler product."""
    n = 1+b*p*p
    factors = [(int(q), int(e)) for q, e in fmpz(n).factor()]
    prime = bool(fmpz(n).is_prime())
    divisors = [(1, 0)]
    for index, (q, e) in enumerate(factors):
        divisors = [(d*q**i, mask ^ ((i % 2) << index))
                    for d, mask in divisors for i in range(e+1)]
    assert len({d for d, _ in divisors}) == len(divisors)
    assert all(n % d == 0 for d, _ in divisors)
    choices = 0
    for sign_mask in range(1 << len(factors)):
        if (divisors[-1][1] & sign_mask).bit_count() % 2 == 0:
            continue
        choices += 1
        value = sum(-d if (mask & sign_mask).bit_count() % 2 else d
                    for d, mask in divisors)
        factored = 1
        for i, (q, e) in enumerate(factors):
            x = -q if sign_mask >> i & 1 else q
            factored *= sum(x**j for j in range(e+1))
        assert value == factored
        assert (value % p == 0) == prime
    return prime, choices


def scaled():
    """Smaller fields with nonempty ranges. The proof starts at P > 2^240."""
    inputs = primes = sign_choices = 0
    starts = (10000, 50000, 100000, 500000, *range(1000000, 10000001, 1000000))
    for start in starts:
        p = start+1
        while (p-1) % 7 == 0 or not fmpz(p).is_prime():
            p += 2
        maximum = cube_floor(p*p)//256
        assert (256*maximum)**3 <= p*p < (256*(maximum+1))**3
        for b in range(2, maximum+1, 2):
            prime, choices = direct(p, b)
            inputs += 1
            primes += prime
            sign_choices += choices
    print("Scaled inputs, primes, sign choices", inputs, primes, sign_choices)


def cancellation(p, e, x, y):
    """Exercise the branch equations on real composite zeros outside the proved range."""
    q = abs(x)
    assert fmpz(p).is_prime() and fmpz(q).is_prime()
    assert (p-1) % 7 and y % 2 and gcd(y, q) == 1
    assert isqrt(y)**2 != y
    n = x**e*y
    b, rem = divmod(n-1, p*p)
    assert rem == 0 and b % 2 == 0 and (256*b)**3 > p*p
    k, rem = divmod(sum(x**j for j in range(e+1)), p)
    assert rem == 0 and k % 2 == 1
    t, rem = divmod(y-x, p)
    assert rem == 0 and t % 2 == 0
    assert (k*x*(x-1)+t) % p == 0
    if e == 2:
        w = 2*x+1
        assert (k*w-t) % p == (3*k+t*w) % p == 0
        if q >= p:
            lifted, rem = divmod(y*y+y+1, p)
            assert rem == 0 and lifted % 2
            assert (3*lifted-2*t*(2*y+1)) % p == 0
    if e == 4:
        w = 4*x+1
        d = x*x+2*x+3
        f = 4*x**3+3*x*x+2*x+1
        u, rem = divmod(k*w-t*d, p)
        assert rem == 0 and u % 2
        v, rem = divmod(5*k+t*f, p)
        assert rem == 0 and v % 2
        assert 16*k*k == v*d+u*f and 16*k*t == v*w-5*u
        assert (25*u*u-t*t*(41*v+10*u)) % w == 0
    if e == 8:
        d = x**4+x**3+x*x+2*x+2
        assert (k*(2*x+1)-t*d) % p == 0


def constants():
    p = 136279841
    assert (pow(2, p, 7)-2) % 7
    assert 3*(59633129+28+8) < 2*(p-1)
    # Upper bounds in the degree-four elimination.
    assert 400*100 < 2**(240//12)
    assert 42*7*64*400 < 256**3


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    constants()
    scaled()
    examples = (
        (7, 2, -3, 11), (7, 2, -17, 39), (31, 2, 5, 1307), (103, 2, -47, 365),
        (191, 4, -7, 28261), (2411, 4, -13, 6799007),
        (2251, 4, -19, 3624091), (19, 8, -3, 149),
        (1063, 8, 7, 17015), (23, 10, 3, 739),
    )
    for row in examples:
        cancellation(*row)
    print("Composite cancellation examples", len(examples))
    print("CPU seconds", round(process_time()-start, 3))
