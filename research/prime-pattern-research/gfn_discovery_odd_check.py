"""Independent integer replay of the odd terminal product and root constraints."""

from math import gcd, isqrt, prod


BITS = 332_192_806
CAPS = (1_103_626_241, 1_227_133_513, 2_147_483_647)
RANGE = range(3, 190, 2)


def price(wide, r, s, f, mode):
    """Count twice the ordinary products per frequency group."""
    h = 2**s
    # Three products per butterfly and an alternating correction on one branch.
    layers = 6*s + s + 3
    if mode == "control":
        assert (r, s, f) == (8, 18, 11)
        # Original 16-word terminal, 2 length-eight groups.
        ordinary = 24 + 8*3 + 16*2 + 3
        end = ordinary + 72*wide
    else:
        pairs = {"school": r*(r+1)//2, "interpolate": 2*r-1, "split": r, "quadratic": r}
        end = 4*r + 2*wide*pairs[mode]
    # Fold the old paired carry into even and odd cases.
    half, odd = divmod(f, 2)
    carry_wide = 2*(half + odd) + (f + 2)*(half + 1) + 1 + 2*f
    carry = 4*f + 1 + carry_wide*wide
    return h*(f*(r*layers + end) + 2*r*carry)//2


REFERENCES = {w: price(w, 8, 18, 11, "control") for w in (1, 2)}


def phases():
    total = 0
    for r in RANGE:
        for t in range(1, r):
            if gcd(t, r) != 1:
                continue
            terms = [(2*r - 1 - e) * (2 if (e+t) // r else 1) for e in range(r)]
            assert max(terms) == 2*(r+t-1)
            assert (r+t-1)**r >= 2**(t-1) * r**r
            assert ((r+t-1)**r == 2**(t-1) * r**r) == (t == 1)
            total += 1
    print("Sharp phases", total)


def sieve():
    # Element i represents 2048*i+1. Preserve a striking prime's own slot.
    bound = CAPS[-1]
    step = 2048
    size = (bound-1)//step + 1
    live = bytearray([1])*size
    live[0] = 0
    limit = isqrt(bound)
    small = bytearray([1])*(limit+1)
    for p in range(3, limit+1, 2):
        if not small[p]:
            continue
        if p*p <= limit:
            small[p*p::2*p] = bytes((limit-p*p)//(2*p)+1)
        # First multiple of p congruent to one modulo 2048.
        multiple = p*pow(p, -1, step)
        first = (multiple-1)//step
        if multiple == p:
            first += p
        live[first::p] = bytes(len(range(first, size, p)))
    return live


def inventory(live, cap, s, r):
    stride = r << (s-10)
    top = (cap - 1)//2048
    for i in range(top - top % stride, 0, -stride):
        if live[i]:
            p = 2048*i + 1
            if r == 1 or pow(4, (p//2)//r, p) == 1:
                yield p


def quadratic(p, r):
    if (p*p - 1) % r:
        return False
    splits = pow(2, (p*p-1)//r, p) == 1
    assert splits == (pow(2, (p-1)//gcd(r, p-1), p) == 1)
    return splits


def quadratic_fixtures():
    cases = tests = 0
    for p in (5, 7, 11, 13, 17, 29, 31):
        d = next(i for i in range(2, p) if pow(i, p//2, p) == p-1)
        roots = {r: 0 for r in (3, 5, 7, 9) if r % p}
        for x in range(p):
            for y in range(p):
                a, b = 1, 0
                for power in range(1, 10):
                    a, b = (a*x+d*b*y) % p, (a*y+b*x) % p
                    if power == 2:
                        product, cross = (x+y)*(x+d*y), x*y
                        assert (a, b) == ((product - (d+1)*cross) % p, 2*cross % p)
                        cases += 1
                    if power in roots and (a, b) == (2, 0):
                        roots[power] += 1
        for r, n in roots.items():
            assert (n == r) == quadratic(p, r)
            tests += 1
    print("Quadratic products, root fixtures", cases, tests)


def exceeds(q, r, s, floors=False):
    m = r << s
    a, fraction = divmod(2*BITS - 2**s, m)
    numerator = 2*q
    denominator = m << a
    if floors:
        bits = min(24, BITS//m - 1)
        assert bits >= 1
        numerator <<= 2*bits
        denominator *= (2**bits - 1)**2
    if numerator <= denominator:
        return False
    if numerator >= 2*denominator:
        return True
    # Compare a 24-bit rational enclosure to the remaining fractional power.
    low = (numerator << 24)//denominator
    for power in (8, 32, 128, 512, 2048):
        target = 1 << (24*power + fraction*power//m)
        if (low+1)**power <= target:
            return False
        if low**power >= 2*target:
            return True
    raise ArithmeticError("guard precision")


def field_count(fields, r, s, f0):
    if len(fields) < f0:
        return None
    q = prod(fields[:f0])
    for count in range(f0, len(fields)+1):
        if exceeds(q, r, s):
            return count
        if min(price(w, r, s, count, "split") - REFERENCES[w] for w in (1, 2)) < 0:
            assert not exceeds(q, r, s, floors=True)
        if count < len(fields):
            q *= fields[count]
    return None


def panel(live, cap, mode):
    records = []
    split_gaps = []
    possible = [0, 0]
    for s in range(1, 29):
        if mode != "split" and s >= 10:
            common = tuple(inventory(live, cap, s, 1))
        for r in RANGE:
            m = r << s
            f0 = 2*BITS//(31*m) + 1
            if s < 15:
                contenders = [price(w, r, s, f0, mode) < REFERENCES[w] for w in (1, 2)]
                if not any(contenders):
                    continue
                assert s >= 10
                possible = [old + yes for old, yes in zip(possible, contenders)]
            if mode == "split":
                fields = tuple(inventory(live, cap, s, r))
                if s < 15:
                    split_gaps.append((f0-len(fields), s, r, len(fields), f0))
            elif mode == "quadratic":
                fields = tuple(p for p in common if quadratic(p, r))
            else:
                fields = common
            f = field_count(fields, r, s, f0)
            if f is not None:
                records.append((r, s, f))
    print("Cap, terminal, long rows, optimistic short", cap, mode,
          sum(s >= 15 for r, s, f in records), possible)
    if split_gaps:
        print("Short split count, closest gap, most fields", len(split_gaps),
              min(split_gaps), max(split_gaps, key=lambda row: row[3]))
    if mode == "quadratic":
        for r in range(3, 16, 2):
            entries = [(s, f) for odd, s, f in records if odd == r and s >= 15]
            fewest = min((f, s) for s, f in entries)
            front = [min((price(w, r, s, f, mode), s, f) for s, f in entries) for w in (1, 2)]
            print("Odd, fewest (f,s), cheapest (price,s,f)", r, fewest, front)
    for w in (1, 2):
        for short in (False, True):
            band = [(price(w, r, s, f, mode), r, s, f) for r, s, f in records if (s < 15) == short]
            if band:
                print(w, "short" if short else "long", sum(p < REFERENCES[w] for p, *_ in band), min(band))
                if mode == "quadratic":
                    headroom = [((REFERENCES[w]-p)/(r*f*2**s), r, s, f)
                                for p, r, s, f in band if p < REFERENCES[w]]
                    if headroom:
                        print("Largest fee per input word per field", max(headroom))


if __name__ == "__main__":
    assert 7*CAPS[1] < 2**33 <= 7*(CAPS[1]+1)
    print("Reference", REFERENCES)
    phases()
    live = sieve()
    for cap in CAPS:
        print("Inventory", cap, [len(tuple(inventory(live, cap, s, 1))) for s in (15, 18, 19, 20)])
        panel(live, cap, "school")
    for mode in ("split", "interpolate"):
        panel(live, CAPS[0], mode)
    quadratic_fixtures()
    panel(live, CAPS[0], "quadratic")
