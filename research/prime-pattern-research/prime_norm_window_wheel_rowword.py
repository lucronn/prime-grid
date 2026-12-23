"""One binary recurrence per panel, with a two-hit rank decoder."""

from collections import Counter, defaultdict
from decimal import Decimal as D
from itertools import combinations
from math import comb, isqrt

import prime_norm_window_wheel_dissect as law
import prime_norm_window_wheel_orderedblocks as ordered


def mul(a, b):
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
    return result


def mod(a, poly):
    while a.bit_length() >= poly.bit_length():
        a ^= poly << (a.bit_length()-poly.bit_length())
    return a


def shift(a, poly):
    a <<= 1
    return a ^ poly if a.bit_length() == poly.bit_length() else a


def back(a, poly):
    return (a ^ (poly if a & 1 else 0)) >> 1


def power(k, poly):
    base, z = 2, 1
    while k:
        if k & 1:
            z = mod(mul(z, base), poly)
        base = mod(mul(base, base), poly)
        k >>= 1
    return z


def register(f):
    n = f.bit_length()-1
    period = 2**n-1
    assert all(period % p for p in range(2, isqrt(period)+1))
    assert power(period, f) == 1 and mod(2, f) != 1
    rev = int(f"{f:b}"[::-1], 2)
    assert f != rev
    g = mul(3, mul(f, rev))
    assert power(period, g) == 1
    assert g.bit_length() == 2*n+2
    return g


def projections(word, f):
    a = mod(word, f)
    b = 0
    for j in range(word.bit_length()-1, -1, -1):
        b = back(b, f) ^ (word >> j & 1)
    return a, b


def decode(word, n, f, g, *, wrong_reciprocal=False):
    if not 0 < word < 1 << (g.bit_length()-1):
        return ()
    a, b = projections(word, f)
    if wrong_reciprocal:
        b = a
    if not a or not b:
        return ()
    single = word.bit_count() % 2
    ab = mod(mul(a, b), f)
    roots = []
    tag = 1
    check = 0
    for i in range(n):
        valid = tag == word if single else (b ^ a) == ab
        if valid:
            roots.append(i)
            check ^= tag
        a, b, tag = back(a, f), shift(b, f), shift(tag, g)
    if len(roots) != 2-single or check != word:
        return ()
    return tuple(roots)


def verify_registers():
    cases = Counter()
    for f in (0b1011, 0b100101, 0b10000011):
        g = register(f)
        n = min(31, 2**(f.bit_length()-1)-1)
        tags = [power(i, g) for i in range(n)]
        valid = {}
        reduced = {}
        g_short = mul(f, int(f"{f:b}"[::-1], 2))
        for size in range(4):
            for support in combinations(range(n), size):
                word = 0
                for i in support:
                    word ^= tags[i]
                got = decode(word, n, f, g)
                assert got == (support if size <= 2 else ())
                if size <= 2:
                    assert word not in valid
                    valid[word] = support
                    reduced[mod(word, g_short)] = support
                    if size == 2:
                        wrong = decode(word, n, f, g, wrong_reciprocal=True)
                        cases["pair wrong reciprocal"] += wrong != got
                else:
                    short = mod(word, g_short)
                    cases["ambiguous triples without parity"] += short in reduced
                cases[size] += 1
        for support in combinations(range(n), 4):
            i, j, k, l = support
            word = tags[i] ^ tags[j] ^ tags[k] ^ tags[l]
            if word in valid:
                assert len(valid[word]) == 2
                assert decode(word, n, f, g) == valid[word]
                cases["four to two"] += 1
        for i, w in enumerate(tags):
            assert decode(w, i, f, g) == ()
            a, b = projections(w, f)
            assert mod(mul(a, b), f) == 1
            cases["wrong reciprocal"] += a != b
        assert not decode(g, n, f, g)
        if f == 0b100101:
            for word in range(2048):
                expected = valid.get(word, ())
                if any(i >= 13 for i in expected):
                    expected = ()
                assert decode(word, 13, f, g) == expected
                cases["short alphabet"] += 1
    assert cases["ambiguous triples without parity"] and cases["four to two"]
    assert cases["pair wrong reciprocal"]
    print("decoder", dict(cases))


def row_word(f, step, n, g, stats):
    top = f+(n-1)*step
    rows = defaultdict(list)
    vertical = defaultdict(list)
    j = 0
    while (t := j*(j+1)//2) <= top:
        q, key = divmod(t, step)
        rows[q].append(key)
        j += 1
    for y in range(2, isqrt(36*top+4)+1, 2):
        if y % 18 not in (2, 16):
            continue
        u = (y*y-4)//36
        minus_b, key = divmod(f-u, step)
        assert 0 <= -minus_b < n
        vertical[-minus_b].append(key)
        stats["carry"] += u % step > f
    table = defaultdict(int)
    union = defaultdict(int)
    tag = 1
    ans = missing = wrong = reversed_sum = 0
    for q in range(n):
        for key in rows[q]:
            table[key] ^= tag
            union[key] |= tag
        block = ignored = 0
        for key in vertical[n-1-q]:
            block ^= table[key]
            ignored ^= union[key]
        ans = shift(ans, g) ^ block
        missing ^= block
        wrong = shift(wrong, g) ^ ignored
        reversed_sum ^= mod(mul(block, tag), g)
        tag = shift(tag, g)
    stats["missing"] += ans != missing
    stats["OR"] += ans != wrong
    stats["direction"] += ans != reversed_sum
    stats["final tag"] += ans != mod(mul(ans, power(n-1, g)), g)
    return ans


def direct_controls():
    f = 0b100101
    g = register(f)
    for start in (0, 1067):
        stats = Counter()
        for origin in range(start, start+13):
            for step in (origin+1, origin+2, 2*origin+5):
                counts = [law.row.direct(17+72*(origin+j*step)) for j in range(31)]
                stats["zero"] += counts.count(0)
                stats["multiple"] += sum(c > 1 for c in counts)
                for n in (5, 16, 31):
                    word = row_word(origin, step, n, g, stats)
                    polynomial = sum((x % 2) << i for i, x in enumerate(counts[:n]))
                    assert word == mod(polynomial, g)
                    stats["queries"] += 1
        print("direct", start, dict(stats))
        assert all(stats[k] for k in ("carry", "missing", "direction", "final tag", "OR", "zero", "multiple"))


def prices():
    f = (1 << 19) + 39
    g = register(f)
    print("register", hex(f), hex(g), "degree", g.bit_length()-1)
    delta = D("3.644638e-11")
    transfer = 16*4*delta*((1+D(2)**-80)*(1+D(2)**-88)).sqrt()
    loss = law.LOSS+transfer
    def net(h):
        score = ordered.FIRST*h-ordered.PAIR*comb(h, 2)
        return 1-(1-score)**16-loss
    lo, hi = 315000, 360000
    while hi-lo > 1:
        mid = (lo+hi)//2
        if net(mid) >= D(".5"):
            hi = mid
        else:
            lo = mid
    h = hi
    assert net(lo) < D(".5") <= net(h)
    assert 1-(1-ordered.FIRST*360000)**16 < D(2)/3
    print("H, rows, transfer, floor", h, 16*h, f"{transfer:.12g}",
          f"{net(lo):.15f}", f"{net(h):.15f}")
    print("number of states, lower bits", h*(h+1)//2+1, (h*(h+1)//2).bit_length(),
          1+(h*(h-1)//2).bit_length())
    rows = 16*h
    cash = ordered.budget(False)-18
    for price, k, m in ((D(".01"), 325180, 1614), (D(1), 325221, 163),
                        (D(10), 325313, 54), (D(100), 325613, 17)):
        calls = 16*m+law.logceil(k//m)
        old = (cash-calls*price-D(2*16*k)/10**6-D(16*k+calls)/ordered.TRANSPORT)/(16*k)
        room = cash-16*price-D(4*rows)/10**6-D(8*(rows+16))/ordered.TRANSPORT
        rate = room/rows
        saved = room-rows*old
        print("quote", price, "rate per word,bit", f"{rate:.12f}", f"{rate/39:.12f}",
              "relative", f"{rate/old:.12f}", "saved", f"{saved:.5f}",
              f"{100*saved/ordered.YEAR:.7f}", f"{ordered.YEAR/(ordered.YEAR-saved):.9f}")
        if price == 1:
            parity_h = law.minimum(1)
            parity_rows = 16*parity_h
            parity_calls = 16+law.logceil(parity_h)
            single = (cash-parity_calls-D(2*parity_rows)/10**6
                      -D(parity_rows+parity_calls)/ordered.TRANSPORT)/parity_rows
            print("single parity", f"{single:.12f}", "relative", f"{rate/single:.12f}")
            print("room", room, "per class", D(m*h)*rate/(k*old),
                  "per blank call", D(calls*h)*rate/(16*k*old))


if __name__ == "__main__":
    prices()
    verify_registers()
    direct_controls()
