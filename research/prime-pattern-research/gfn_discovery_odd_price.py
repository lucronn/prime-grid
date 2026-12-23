"""Deterministic field and product lower envelopes for odd GFN terminals."""

from functools import cache
from math import gcd, prod

from structure import progression_primes, strong_prime_check


BITS = 332_192_806
CAPS = (1_103_626_241, (2**33-1)//7, 2**31-1)
UNIT = 1 << 20
REFERENCE = {1: 2*974*UNIT + UNIT//8, 2: 2*1136*UNIT + 9*UNIT//8}


def row_check():
    """Use integral radices and align signs for a sharp odd row."""
    cases = rows = wrong_sign = wrong_weight = 0
    for r in range(3, 32, 2):
        for b in range(1, r):
            if gcd(b, r) != 1:
                continue
            h, m = 4, 4*r
            t = 2*b % r
            unit = 10
            weights = [unit**i << ((b*i+r-1)//r) for i in range(m+1)]
            digits = [weights[i+1]//weights[i]//2 for i in range(m)]
            # The maximum over e is the larger of the two jump endpoints.
            bound = h*(r+t-1)*unit**2 * 2**(1+2*b//r) // 4
            assert (r+t-1)**r * 2 >= r**r << t
            worst = 0
            for j in range(1, 2*r, 2):
                value = bad_sign = bad_weight = 0
                for i in range(m):
                    l = (j-i) % m
                    wrap = i+l >= m
                    factor, rem = divmod(weights[i]*weights[l], weights[j]*(weights[m] if wrap else 1))
                    assert not rem and factor in (1, 2)
                    value += factor * digits[i]*digits[l]
                    bad_weight += digits[i]*digits[l]
                    bad_sign += (-1 if wrap else 1) * factor * digits[i]*digits[l]
                e = (-b*(j+2)) % r
                assert value == h*(2*r-1-e)*digits[j]*digits[(j+1) % m]
                wrong_weight += bad_weight != value
                wrong_sign += bad_sign != value
                worst = max(worst, value)
                rows += 1
            assert worst == bound
            cases += 1
    assert wrong_weight and wrong_sign
    print("Phase fixtures, rows, omitted factor/sign detected", cases, rows, wrong_weight, wrong_sign)


def carry(f, wide):
    shared = (f+1)//2
    projection = (f+1)//2 + 2*((f+2)//2)
    matrix = f*((f+2)//2)
    return (shared+projection+matrix+1+2*f)*wide + 4*f+1


def cost(r, s, f, wide, terminal):
    """Count f fields with h terminal groups. All prices have denominator two."""
    h = 1 << s
    if terminal == "school":
        products = r*(r+1)//2
    elif terminal == "interpolate":
        products = 2*r-1
    elif terminal == "split":
        products = r
    else:
        raise ValueError(terminal)
    layers = f*r*(7*s+3)*h//2
    ends = h*f*(2*r+wide*products)
    return layers+ends+h*r*carry(f, wide)


def controls():
    for wide, reference in REFERENCE.items():
        assert carry(11, wide) == 113*wide+45
        assert 2*UNIT*(11*(504+528+83+72*wide)+16*carry(11, wide))//16 == reference
        assert 192*wide*BITS > 31*reference
        assert cost(3, 29, 1, wide, "split") > reference
    for f in range(1, 64):
        for wide in (1, 2):
            columns = [f] + [f+1]*(2+f)
            dots = sum(len(range(0, n, 2)) for n in columns)
            pairs = len(range(1, f+1, 2))
            assert wide*(pairs+dots+1+2*f)+4*f+1 == carry(f, wide)


@cache
def stock(s, cap):
    """Sieve the longest progression once and then take dyadic subsequences."""
    if s == 15:
        base = CAPS[-1]
        if cap == base:
            step = 1 << 16
            fields = progression_primes(step, base)
            assert fields == [p for p in range(step+1, base+1, step) if strong_prime_check(p)]
            return tuple(reversed(fields))
        return tuple(p for p in stock(s, base) if p <= cap)
    return tuple(p for p in stock(s-1, cap) if (p-1) % (2 << s) == 0)


def enough(q, r, s):
    """Test 2Q/m > 2^((2*BITS-h)/m) with a short integer enclosure."""
    h = 1 << s
    m = r*h
    for scale in (64, 256, 1024, 4096):
        lower, rem = divmod(scale*(2*BITS-h), m)
        lhs, rhs = (2*q)**scale, (m**scale) << lower
        if lhs <= rhs:
            return False
        if not rem or lhs > 2*rhs:
            return True
    raise ArithmeticError("increase comparison precision")


def minimum_fields(r, s, cap, split):
    """For short binary transforms allow infinitely many primes at the cap."""
    m = r << s
    f = 2*BITS//(31*m)+1
    if s < 15:
        return f
    primes = stock(s, cap)
    if split:
        primes = tuple(p for p in primes if (p-1) % r == 0 and pow(2, (p-1)//r, p) == 1)
    if f > len(primes):
        return None
    q = prod(primes[:f])
    while not enough(q, r, s):
        if f == len(primes):
            return None
        q *= primes[f]
        f += 1
    assert not enough(q//primes[f-1], r, s)
    return f


def panel(cap, terminal):
    rows = []
    for r in range(3, 191, 2):
        for s in range(1, 29):
            f = minimum_fields(r, s, cap, terminal == "split")
            if f is not None:
                rows.append((r, s, f))
    print("Cap, terminal, number of finite prices", cap, terminal, len(rows))
    for wide in (1, 2):
        reference = REFERENCE[wide]
        prices = sorted((cost(r, s, f, wide, terminal), r, s, f) for r, s, f in rows)
        for short in (False, True):
            band = [row for row in prices if (row[2] < 15) == short]
            if not band:
                continue
            winners = sum(row[0] < reference for row in band)
            print("Wide, short, cheaper, best (price/2^20,r,s,f,change%)", wide, short, winners,
                  [(p/UNIT, r, s, f, round(100*(p/reference-1), 6)) for p, r, s, f in band[:3]])
        if cap == CAPS[0] and terminal == "school":
            for r, s in ((3, 19), (7, 18)):
                p, = [p for p, x, y, f in prices if (x, y) == (r, s)]
                f = minimum_fields(r, s, cap, False)
                saving = (p-reference)/(r << s)
                print("Reopen r,s,f,wide,carry,required decrease/position", r, s, f, wide,
                      carry(f, wide), saving)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    controls()
    row_check()
    print("Inventory below caps at s=15,18,19,20", [[len(stock(s, cap)) for s in (15, 18, 19, 20)]
                                                    for cap in CAPS])
    for field_cap in CAPS:
        panel(field_cap, "school")
    for method in ("interpolate", "split"):
        panel(CAPS[0], method)
