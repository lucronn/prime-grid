"""Unsigned exponent windows for the guarded dense prime family."""

from collections import Counter
from decimal import Decimal as D, localcontext
from math import ceil, isqrt

from prime_norm_window_wheel_binaryline import A, BITS, CAP, R, W, YEAR
from prime_norm_window_wheel_slopebatch import base, interval_upper, price


def chunks(bits, limit):
    """Each pair gives the square count and the exponent of the multiplier."""
    i = 0
    while i < len(bits):
        start = i
        value = int(bits[i])
        i += 1
        if value:
            while i < len(bits) and 2*value+int(bits[i]) <= limit:
                value = 2*value+int(bits[i])
                i += 1
        yield i-start, value


def short_words(limit, k, extended):
    # Independent optimum by partitioning at the LAST digit.
    optimum = {"": 0}
    cases = tails = 0
    for n in range(1, 13):
        counts = Counter()
        for x in range(1 << n):
            word = format(x, f"0{n}b")
            best = min(optimum[word[:-j]]+int(d != 0)
                       for j in range(1, n+1) if (d := int(word[-j:], 2)) <= limit)
            optimum[word] = best
            parts = list(chunks(word, limit))
            assert sum(d != 0 for _, d in parts) == best
            assert "".join(format(d, f"0{width}b") for width, d in parts) == word
            counts[best] += 1
            cases += 1
        # full[t] counts t-bit strings ending just after m complete products.
        full = Counter({0: 1})
        for m in range(n+1):
            over = sum(c*((1 << (n-t))-1) for t, c in full.items())
            assert over == sum(c for j, c in counts.items() if j > m)
            tails += 1
            more = Counter()
            for t, c in full.items():
                for end in range(t+k, n+1):
                    more[end] += c*((1 << (k-1))-extended)
                    if end < n:
                        more[end+1] += c*2*extended
            full = more
    print("limit, short strings, exact tail counts", limit, cases, tails)


def miniature():
    a, width = 11, 11
    length = a+width+8
    step = 1 << a
    top = 1 << length
    guard = 1 << (length+1-2*a)
    sieve = bytearray([1])*(isqrt(2*top)+1)
    for p in range(2, isqrt(len(sieve))+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((len(sieve)-1-p*p)//p+1)
    primes = [p for p in range(2, len(sieve)) if sieve[p]]
    stats = Counter()
    prefixes = set()
    residues = set()
    for v in range(1 << width):
        n = top+1+step*(3+18*v)
        assert n % 72 == 17 and n < 2*top
        prefix, low = divmod(9*v+1, 1 << width)
        prefixes.add(prefix)
        residues.add(low)
        skip = ((n-1)//step) % step <= guard
        prime = all(n % p for p in primes if p*p <= n)
        stats["prime"] += prime
        stats["skip"] += skip
        stats["lost prime"] += skip and prime
        exponent = (n-1)//2
        for b, limit in ((3, 39), (6, 23)):
            digits = [(7, prefix), *chunks(format(low, f"0{width}b"), limit),
                      (1, 1), (a-1, 0)]
            value, power = b, 1
            for squares, digit in digits:
                for _ in range(squares):
                    value = value*value % n
                value = value*b**digit % n
                power = (power << squares)+digit
            assert power == exponent and value == pow(b, exponent, n)
            assert not prime or value == n-1
            assert skip or (value == n-1) == prime
            stats["powers"] += 1
    assert prefixes == set(range(9)) and len(residues) == 1 << width
    assert stats["lost prime"] and stats["skip"] == guard
    print("guarded controls", dict(stats), "prefixes", len(prefixes))


def cap(k, extension):
    mu = 1+k+extension
    count = ceil(W/mu)+40000
    lam = D(".0025")
    z = (-lam).exp()
    moment = z**k*(1-extension+extension*z)/(2-z)
    tail = (lam*(W-1)+count*moment.ln())/D(2).ln()
    print("mean, count including exterior, log2 bound", mu, count+2, f"{tail:.9f}")
    assert tail < -385
    return count+2


def calendar():
    assert 2*R-1-A == W+7 and (2*R+1) % 64 == 41
    assert 2*R+1-3*A == -86 and BITS-3*A == -67
    assert 3**39 < 2**62 <= 3**40 and 6**23 < 2**62 <= 6**24
    assert int((2*R+1)*D(2).log10())+1 == 100_000_000
    n3, n6 = cap(5, D(".25")), cap(4, D(".5"))
    assert base.high.GAIN_HI*(1+base.high.EPS) < 11
    assert 11*20*491714 < 2**27
    h = 491714
    values = [interval_upper(1, 20, True, i, i)+D(2)**-22-D(2)**-4 for i in (h-1, h)]
    assert values[0] < D(".5") < values[1]
    print("net floor", *(f"{v:.12f}" for v in values))
    room, tape, flags, old = price(1, 20, h, True)
    print("tape, flags, old proof, old room", tape, flags, f"{old:.6f}", f"{room:.6f}")
    square = D(".0066899224")
    scale = (D(BITS)/(2*R+1))**2
    padded = 2*(BITS-2)*square
    binary = D(".005")*CAP
    assert abs((padded+binary)*scale+2-old) < D("1e-17")
    exact = 2*(2*R-1)*square
    print("exact binary, breaks ms", f"{exact+binary+2:.6f}",
          *(f"{x:.9f}" for x in (D(2*CAP)/n3, D(3*CAP)/n6, D(5*CAP)/(n3+n6))))
    for ms3, ms6 in ((1, 1), (2, 3), (4, 6), (7, 7), (8, 8)):
        products = D(ms3*n3+ms6*n6)/1000
        same = (padded+products)*scale+2
        actual = exact+products+2
        free = room+old-actual
        print("ms", ms3, ms6, "padded, exact, days, room, sec/rank, %, ratio, year %",
              *(f"{v:.7f}" for v in (same, actual, actual/86400, free, free/(20*h),
                                      100*(1-same/old), old/same, 100*(old-actual)/YEAR)))
    print("separate proof prices", *(f"{exact/2+1+D(ms*n)/1000:.6f}"
                                      for n, ms in ((n3, 2), (n6, 3))))


if __name__ == "__main__":
    short_words(39, 5, 4)
    short_words(23, 4, 4)
    # At cap 24 a refused fifth bit after 1100 is always one.
    rejected = [s[4] for i in range(32) if next(chunks(s := "1100"+format(i, "05b"), 24))[0] == 4]
    assert rejected == ["1"]*16
    print("dependent rejected bits at 24", Counter(rejected))
    miniature()
    with localcontext() as ctx:
        ctx.prec = 50
        calendar()
