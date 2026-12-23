"""Check conditional character support and exact orders on reduced GFN fields."""

from collections import Counter
from math import gcd, isqrt, prod


def has_order(x, order, p, primes):
    return pow(x, order, p) == 1 and all(
        pow(x, order//q, p) != 1 for q in primes if order % q == 0
    )


def control(exponent, d, q):
    base = 2*d
    n = base**exponent
    p = n+1
    m = (1 << exponent)*q
    assert n % (m*q) == 0
    assert all(p % j for j in range(2, isqrt(p)+1))
    assert has_order(3, n, p, (2, q))
    fourth = {pow(3, i*(n//4), p): i for i in range(4)}
    assert len(fourth) == 4
    size = n//m
    assert size > 16*(isqrt(p)+2)
    assert pow(3, size, p) != 1

    def code(z):
        return fourth[pow(z, n//4, p)]

    def sign(z):
        value = pow(z, n//2, p)
        assert value in (1, p-1)
        return int(value == p-1)

    x, step = 3, pow(3, m, p)
    assert has_order(step, size, p, (q,))
    counts, higher = Counter(), Counter()
    branch = Counter()
    literal = (code(2) % 2, code(4) % 2)
    for j in range(size):
        minus, plus = code(x-1), code(x+1)
        a = (minus-plus) % 4
        b = (minus if a % 2 == 0 else plus) % 2
        bit = b ^ (a % 2)  # Sign bit of x-1, recovered from the adaptive path.
        assert bit == minus % 2
        counts[a, b] += 1
        odd_code = (1+m*j) % (q*q)
        higher[a, b, odd_code] += 1
        if (minus % 2, plus % 2) == literal:
            branch[a, b] += 1
        if j < 128:
            ratio = (x*x-1)*pow((x+1)**2, -1, p) % p
            assert code(ratio) == a
            assert sign(x+1 if a % 2 else x-1) == b
            assert code(ratio*(x-1)**2 % p) == (a+2*bit) % 4
            assert sign(x*x-1) == a % 2
            assert code(x*pow((x-1)**2, -1, p) % p) == (1-2*bit) % 4
            assert pow(x, n//(q*q), p) == pow(3, odd_code*(n//(q*q)), p)
            z = x
            for e in (1, 2, 5, 11):
                if e > 1:
                    z = z*z*(3 if e % 2 else 1) % p
                assert has_order(z, n//gcd(e, n), p, (2, q))
                assert pow(z, size, p) == pow(3, e*size, p)
        x = x*step % p
    assert x == 3 and len(counts) == 8
    max_error8 = max(abs(8*v-size) for v in counts.values())
    assert max_error8 <= 16*(isqrt(p)+1)
    expected = {(a, literal[0] if a % 2 == 0 else literal[1])
                for a in range(4) if a % 2 == literal[0] ^ literal[1]}
    assert set(branch) == expected
    print("Field, m, coset size, path counts", p, m, size, [counts[k] for k in sorted(counts)])
    print("Maximum error, literal branches, extended paths / possible, minimum count",
          max_error8/8, dict(branch), len(higher), 8*q, min(higher.values()))

    # Removing the q projection permits an x of lower order.
    smaller = m//q
    t = q*pow(q, -1, smaller)
    y = pow(3, t, p)
    assert pow(y, n//smaller, p) == pow(3, n//smaller, p)
    assert has_order(y, n//q, p, (2, q))
    # Append all bits of q after its leading one. The log increment is 2^k*m*j.
    power = 1 << (q.bit_length()-1)
    j = -pow(power*smaller, -1, q) % q
    y = pow(3, 1+m*j, p)
    later = pow(y, power, p)*pow(3, q-power, p) % p
    assert has_order(y, n, p, (2, q)) and pow(later, n//(q*q), p) == 1
    changes = 0
    for j in range(size):
        index = gcd(q+power*m*j, n)
        changes += index != q
        if j % q == 0:
            assert index == q
    assert changes == size//q
    print("State order changes at literal exponent q, before / after tightening", changes, 0)


def budget():
    length = 1 << 23
    first = 833546486976
    assert first > 1 << 39 and first < 1 << 40
    # Bound the bit length without computing a target-sized power.
    # Round downward after every square, keeping at most one hundred top bits.
    top, shift = first, 0
    for _ in range(23):
        square = top*top
        discard = max(0, square.bit_length()-100)
        top, shift = square >> discard, 2*shift+discard
    assert top.bit_length()-1+shift >= 332192806
    assert prod((5, 7, 11, 13, 17, 19, 23, 29, 31, 37)) > 1 << 36
    for shift in (4, 10):
        gates_and_bits = 166095990-shift*length
        assert gates_and_bits+41+2+shift*length+369 <= 166096402
        print("Shift, joint gates and bits", shift, gates_and_bits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic assertions")
    budget()
    control(2, 343, 7)
    control(4, 71, 71)
