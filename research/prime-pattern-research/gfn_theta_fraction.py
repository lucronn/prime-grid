"""Real-fraction join reference with truncated base-2^29 digits."""

from collections import Counter, defaultdict
from random import Random

from gfn_theta_unit_screen import L, R, axes, prepare, slots


B = 1 << 29
WORD = 1 << 32
PANELS = (1375362613249, 43980666437633, 5902958103587190734849,
          377789318629571751313409, 12089258196146291830947841,
          16924961474604808512995329)


def digits(number, length):
    assert 0 <= number < B**length
    return [(number >> (29*i)) % B for i in range(length)]


def weights(q, scale):
    # One uniform remainder gives the same distribution on scales.
    assert q % (1 << 24) == 1 and q < B**3//8 and 0 <= scale < q
    quotient, rem = divmod(scale*B**7, q)
    assert quotient == (-rem * pow(q, -1, B**7)) % B**7
    assert (quotient*q+rem)//B**7 == scale
    return digits(quotient, 7)


def streamed_weights(q, seed):
    # Round the seed product up at digit three, then cancel each
    # remaining digit modulo B. The last column needs low words only.
    p = digits(seed, 3)
    mod = digits(q, 3)
    inverse = (2-mod[0]) % B
    assert mod[0]*inverse % B == 1
    carry = 0
    for k in range(3):
        total = carry + B-1 + sum(mod[i]*p[k-i] for i in range(k+1))
        carry = total >> 29
    upper = mod[1]*p[2] + mod[2]*(p[1]+B*p[2])
    assert carry+upper == (seed*q+R-1)//R
    for k in range(3, 7):
        cross = mod[1]*p[k-1]+mod[2]*p[k-2]
        if k == 6:
            no_carry = (-cross*inverse) % B
        digit = (-(cross+carry)*inverse) % B
        p.append(digit)
        if k < 6:
            carry = (cross+carry+digit*mod[0]) >> 29
    numerator = sum(x << (29*i) for i, x in enumerate(p))
    remainder = -seed*q % R
    scale, low = divmod(numerator*q+remainder, B**7)
    assert not low and 0 <= scale <= q
    assert numerator == (-remainder*pow(q, -1, B**7)) % B**7
    return scale, p, no_carry != p[6]


def preweight(q, scale, p, x):
    # Diagonals 2 through 6 only. Each digit sum fits 64 bits.
    terms = digits(x, 3)
    carry = 2*B
    v = 0
    for k in range(2, 7):
        total = carry + sum(terms[i]*p[k-i] for i in range(3))
        assert total < 2**64
        if k > 2:
            v += (total % B) << (29*(k-3))
        carry = total >> 29
    error = (B**4*scale*x-v*q+2*q) % (B**4*q) - 2*q
    assert -2*q <= error < 2*q
    return digits(v, 4)


def terminal(q, scale, x, v, y):
    a, c, d, e = v
    f, g, h = digits(y, 3)
    # The reference checks both high-only variants and the version
    # retaining the complete diagonal two. All values are cyclic.
    high = ((a << 3)*(h << 3) >> 32) + ((c << 3)*(g << 3) >> 32)
    high += (d << 3)*(f << 3) >> 32
    low = ((c << 3)*h + (d << 3)*g + (e << 3)*f) % WORD
    correction = ((a+c+f+g) >> 27) + 6
    raw = (high+low+correction) % WORD
    raw26 = (high+low+24) % WORD
    plain = (a*h >> 29) + (c*g >> 29) + (d*f >> 29)
    raw25 = (plain + (low >> 3) + 6) % B
    full26 = (8*(a*h+c*g+d*f) + (low+24)*B) % (WORD*B)
    ideal = B*((scale*x*y) % q)
    for value, unit, bits in ((raw, 8, 27), (raw26, 8, 26), (raw25, 1, 25),
                              (full26, 8*B, 26)):
        error = (value*q - unit*ideal) % (unit*B*q)
        assert 0 < error < (unit*B >> (bits+1))*q
    return (raw >> 5, raw26 >> 6, raw25 >> 4, full26 >> 35,
            raw >> 4, ((high+low) % WORD) >> 5)


def panel(plan, reverse, q, scale, p):
    seeds, codes, values, rows, chosen = plan
    # Multiply the signed small factors first. Power the resulting
    # integers independently instead of evaluating the device schedule.
    bases = [0] + [-(code & 65535) if code >> 31 else code & 65535
                   for code in codes[1:seeds+1]]
    for code in codes[seeds+1:]:
        a, b = slots(code)
        bases.append(bases[a]*bases[b])
    cache = {}

    def residue(base):
        if base not in cache:
            factor = -16*base if base < 0 else base
            cache[base] = pow(factor, -L if reverse else L, q)*R % q
        return cache[base]

    v = {i: preweight(q, scale, p, residue(bases[i])) for i in chosen}
    keys, tags = [], []
    for number, row in zip(values, rows, strict=True):
        head = bases[row[0]]
        tail = bases[row[1]]*(bases[row[2]] if len(row) == 3 else 1)
        assert head*tail == (-number if reverse else number)
        x, y = residue(head), residue(tail)
        key = pow(16*number, -L, q) if reverse else pow(number, L, q)
        assert (x*y-key*R**2) % q == 0
        keys.append(key)
        tags.append(terminal(q, scale, x, v[row[0]], y))
    return keys, list(zip(*tags))


def join(left, right, bits, rotation, exact):
    width = 1 << bits
    buckets = defaultdict(list)
    for i, tag in enumerate(left):
        key = (tag+rotation) % width
        buckets[key >> (bits-11)].append((i, key))
    checks = walked = extra = 0
    found = set()
    for j, tag in enumerate(right):
        a = (rotation-tag) % width
        b = (a-1) % width
        heads = {a >> (bits-11), b >> (bits-11)}
        extra += len(heads)-1
        for head in heads:
            for i, value in buckets[head]:
                walked += 1
                if value in (a, b):
                    checks += 1
                    if (i, j) in exact:
                        found.add((i, j))
    assert found == exact
    return checks-len(found), walked, extra


def stress(rng):
    failures = [0, 0]
    signs = [Counter() for _ in range(4)]
    total = 0
    for q in (PANELS[0], *PANELS[-2:], (1 << 84)-(1 << 24)+1):
        edges = [1, B-1, B, q-1, q//2, q-B, q//B]
        if q > B*B:
            edges.extend([B*B-1, B*B, q-B*B])
        for scale in (0, 1, q-1, q//(1 << 28), rng.randrange(q)):
            p = weights(q, scale)
            pairs = [(x, y) for x in edges for y in edges]
            pairs.extend((rng.randrange(1, q), rng.randrange(1, q)) for _ in range(64))
            for x, y in pairs:
                lhs, rhs = [terminal(q, scale, z, preweight(q, scale, p, z), y)
                            for z in (x, q-x)]
                for k, bits in enumerate((27, 26, 25, 26, 28, 27)):
                    residue = (lhs[k]+rhs[k]) % (1 << bits)
                    if k < 4:
                        assert residue in (0, (1 << bits)-1)
                        signs[k][int(residue == 0)] += 1
                    else:
                        failures[k-4] += residue not in (0, (1 << bits)-1)
                total += 1
    assert all(len(freq) == 2 for freq in signs) and all(failures)
    print("Planted pairs, signs, faulty variants", total, signs, failures)


def panels(left, right, rng, seed=None):
    for q in PANELS:
        if seed is None:
            scale = rng.randrange(q)
            p = weights(q, scale)
        else:
            scale, p, _ = streamed_weights(q, seed)
        xs, a = panel(left, False, q, scale, p)
        ys, b = panel(right, True, q, scale, p)
        keys = defaultdict(list)
        for i, key in enumerate(xs):
            keys[key].append(i)
        exact = {(i, j) for j, key in enumerate(ys) for i in keys.get(q-key, ())}
        assert all(pow(16*left[2][i]*right[2][j], L, q) == q-1 for i, j in exact)
        results = [join(a[k], b[k], bits, rng.randrange(1 << bits), exact)
                   for k, bits in enumerate((27, 26, 25, 26))]
        print(q, "hits", len(exact), "false/walks/extra", results)


def run():
    rng = Random(202612215103)
    stress(rng)
    left, right = [prepare(axis, bool(j)) for j, axis in enumerate(axes())]
    count = len(left[4])+len(right[4])
    print("Terminals, original, previous, high-only", 4800*24,
          18*count+4800*9, 15*count+4800*6)
    panels(left, right, rng)
    seed = rng.randrange(R)
    print("Shared seed", seed)
    panels(left, right, rng, seed)
    ceiling_failures = carry_failures = checks = 0
    for q in (*PANELS, (1 << 84)-(1 << 24)+1):
        for seed in (0, 1, R-1, B-1, B, B**2, *[rng.randrange(R) for _ in range(32)]):
            scale, p, changed = streamed_weights(q, seed)
            carry_failures += changed
            quotient = sum(x << (29*i) for i, x in enumerate(p))
            rounded_down = (quotient*q)//R
            ceiling_failures += bool(rounded_down % B**4)
            for x in (1, q-1, q//2):
                v = preweight(q, scale, p, x)
                for y in (1, q-1, q//2):
                    terminal(q, scale, x, v, y)
                    checks += 1
    assert ceiling_failures and carry_failures
    print("Stream arithmetic, floor and carry failures", checks, ceiling_failures, carry_failures)
    for bits in (25, 26, 27):
        for minimum in ((1 << 24)+1, 1 << 72):
            print(bits, minimum.bit_length(), "false, walk bounds",
                  5760000*(1/minimum + 4/2**bits),
                  5760000*(1/minimum+1/1024+2/2**bits))


if __name__ == "__main__":
    run()
