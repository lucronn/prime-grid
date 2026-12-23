"""Check descent, odd-power lifts and the order of the split prime above 2."""
from functools import cache
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz


def core(n):
    """Return the prime in an eligible prime times square, or zero."""
    odd = [(int(p), e) for p, e in fmpz(n).factor() if e % 2]
    if len(odd) == 1 and odd[0][1] % 4 == 1:
        return odd[0][0]
    return 0


@cache
def marks(k):
    total = 1 << (k+2)
    result = {}
    for n in range(3, total, 8):
        p = core(n)
        if p and (q := core(total-n)):
            assert (p, q) not in result
            result[p, q] = n//8
    return result


def lift(t, d, r, bits):
    """Return the new t mod 2^bits by doubling the squared-root trace."""
    assert r % 2 == 1
    modulus = 1 << (bits+3)
    norm = pow(2, d, modulus)
    trace = (8*t+3 - 2*norm) % modulus
    # (V_i, V_{i+1}, norm^{2i}), initially i=0.
    a, b, power = 2, trace, 1
    for bit in bin(r)[2:]:
        middle = (a*b - trace*power) % modulus
        if bit == "0":
            a, b = (a*a-2*power) % modulus, middle
            power = (power*power) % modulus
        else:
            a, b = middle, (b*b-2*norm**2*power) % modulus
            power = (power*power*norm**2) % modulus
    n = (a+2*pow(norm, r, modulus)) % modulus
    assert n % 8 == 3
    return n//8


def independently_lift(t, d, r, bits):
    """Square the trace of ((n + sqrt(-nm))/2)^r and divide by n^r."""
    modulus = 1 << (bits+3)
    n = 8*t+3
    norm = n*pow(2, d, modulus)

    def mul(left, right):
        a, b = left
        c, e = right
        return ((a*c-norm*b*e) % modulus, (a*e+b*c+n*b*e) % modulus)

    original_r = r
    value, base = (1, 0), (0, 1)
    while r:
        if r % 2:
            value = mul(value, base)
        base = mul(base, base)
        r //= 2
    a, b = value
    # Norm of the rth power divided by 2^(dr) is n^r, a unit.
    return (pow(2*a+n*b, 2, modulus)*pow(n, -original_r, modulus) % modulus)//8


def leading_moment(positions, expected):
    for i in range(expected+1):
        assert sum((t & i) == i for t in positions) % 2 == (i == expected)


def reduced_forms(p, q):
    """Class number of -pq by enumerating reduced positive forms."""
    count = 0
    for a in range(1, isqrt(p*q//3)+1):
        for b in range(1, a+1, 2):
            c, rem = divmod(p*q+b*b, 4*a)
            if rem == 0 and a <= c:
                count += 1 if a == b or a == c else 2
    return count


def controls():
    assert [8*lift(0, 1, r, r)+3 for r in (3, 5)] == [27, 3]
    assert (3, 5) not in marks(3) and (3, 5) not in marks(5)
    print("K  marks  full-order  leading-moment")
    for k in (1, 2, 4, 7, 8, 14, 16, 17):
        d = k & -k
        pairs = marks(k)
        leading_moment(pairs.values(), k-1)
        inherited = {} if k == d else marks(d)
        for key, t in inherited.items():
            assert lift(t, d, k//d, k) == pairs[key]
        full = pairs.keys() - inherited.keys()
        leading_moment([pairs[key] for key in full], d-1)
        if k <= 8:
            for p, q in pairs:
                order = 2*(d if (p, q) in inherited else k)
                h = reduced_forms(p, q)
                assert h % order == 0 and (h//order) % 2
        print(k, len(pairs), len(full), d-1)
    # A nonsquarefree lift. Only check the images of the K=7 marks.
    images = [lift(t, 7, 7, 12) for t in marks(7).values()]
    leading_moment(images, 6)
    assert lift(lift(0, 1, 7, 12), 7, 7, 12) == lift(0, 1, 49, 12)
    for d, r in ((1, 7), (2, 7), (7, 7), (3, 17), (16, 20762111)):
        images = [lift(t, d, r, 10) for t in range(1024)]
        for bits in range(1, 11):
            size = 1 << bits
            assert len({t % size for t in images[:size]}) == size
            assert all(images[t] % size == images[t % size] % size for t in range(size, 1024))


def order_ratio(k, maximum):
    m = arb(maximum)
    return m*(3+(2*m*(1+2*m.log())).log())/(2*arb.pi()*k)


def scale(k):
    d = k & -k
    r = k//d
    assert r % 8 in (1, 7) and fmpz(r).is_prime()
    j = k-1
    buckets = 1 << j.bit_count()
    occupied, odd = set(), set()
    for (p, q), t in marks(d).items():
        image = lift(t, d, r, j.bit_length())
        assert image == independently_lift(t, d, r, j.bit_length())
        modulus = 1 << (j.bit_length()+3)
        assert (8*image+3-p) % modulus and (-8*image-3-q) % modulus
        occupied.add(image & j)
        odd.symmetric_difference_update([image & j])
    digits = arb(2).log()/arb(10).log()
    length = 1+int(((k+1)*digits).floor().unique_fmpz())
    assert length > 100_000_000 and (k+2)*digits < length
    lower, upper = 1, k
    assert order_ratio(k, upper) > 1
    while upper-lower > 1:
        midpoint = (lower+upper)//2
        if order_ratio(k, midpoint) < 1:
            lower = midpoint
        else:
            upper = midpoint
    assert order_ratio(k, lower) < 1 < order_ratio(k, upper)
    print(k, length, buckets, len(occupied), buckets-len(odd), lower,
          next(iter(occupied)) if len(occupied) == 1 else "-")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec, ctx.threads = 128, 1
    start = process_time()
    controls()
    print("K  larger-digits  groups  inherited-groups  odd-full-groups  M>  inherited-index")
    for exponent in (332193776, 335542271, 402636799, 536870879):
        scale(exponent)
    ratio = order_ratio(arb(2)**332192840, arb(10)**100000000)
    print("Giant K order ratio", ratio)
    assert ratio < 1
    print("CPU seconds", round(process_time()-start, 3))
