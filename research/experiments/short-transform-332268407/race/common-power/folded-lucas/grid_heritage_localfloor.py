"""Remote dyadic digits and a cyclic Genocchi readout of 1+c*2^j."""
from math import gcd
from time import process_time

from flint import ctx, fmpz
import gmpy2 as g

from grid_heritage_binary import H, L, P, WIDTH, bernoulli, word


def check_parameters(c, l, h):
    r = c.bit_length()
    assert fmpz(c).is_prime() and c % 3 == 1 and 3*c > 2**(r+1)
    assert l % 2 == h % 2 == 1 and 5 <= l < h < 2*l
    assert l.bit_length() == h.bit_length() and l+1 >= r
    assert 2*l >= h+1 and h-l >= 2
    return r


def read(c, l, h, block):
    # At the remote offset the no-hit case has a signed word of -1.
    r = c.bit_length()
    assert -1 <= block < word(h-l)
    return 2*((c*block+(1 << r)) >> (r+1))


def gen_series(n):
    """(exp(x)+1)G(x)=2x. Compute integral coefficients from this identity."""
    seq = [0, 1]
    for j in range(2, n+1):
        if j % 2:
            seq.append(0)
            continue
        total = j
        choose = 1
        for i in range(2, j, 2):
            choose = choose*(j-i+2)*(j-i+1)//(i*(i-1))
            total += choose*seq[i]
        assert total % 2 == 0
        seq.append(-total//2)
    return seq


def exact_period(denom, c, h):
    """The odd denominator divides 2^(c*2^h)-1."""
    if denom == 1:
        return 1
    length = c << h
    assert pow(2, length, denom) == 1
    for p in (2, c):
        while length % p == 0 and pow(2, length//p, denom) == 1:
            length //= p
    return length


def preperiod(num, den):
    """Find the first t with -1 <= (X-(X mod 2^t))/2^t <= 0."""
    lower = (-num//den).bit_length()-1
    upper = (-num).bit_length()
    # Compute the large residue once. Every smaller one is a suffix.
    residue = g.f_mod_2exp(num*g.invert(den, word(upper)), upper)
    for t in range(lower, upper+1):
        tail = num-den*g.f_mod_2exp(residue, t)
        if tail >= -(den << t):
            return t
    raise AssertionError("The numerator width must bound the preperiod")


def reduced(c, l, h):
    r = check_parameters(c, l, h)
    n, m = c << h, c << l
    t = (h+r+1)*n
    start = process_time()
    high, low = bernoulli(n), bernoulli(m)
    x = high-low
    num, den = g.mpz(int(x.numerator)), int(x.denominator)
    mask = word(n)-1
    residue = g.f_mod_2exp(num*g.invert(den, word(t)), t)
    u = g.f_mod_2exp(residue >> (t-h-r), h-l+1)
    if u >= word(h-l):
        u -= word(h-l+1)
    from_tail = read(c, l, h, u)
    elapsed = process_time()-start

    gn = 2*(1-(fmpz(1)<<n))*high
    gm = 2*(1-(fmpz(1)<<m))*low
    assert gn.denominator == gm.denominator == 1
    if n <= 1664:
        seq = gen_series(n)
        assert (int(gn), int(gm)) == (seq[n], seq[m])
    folded = (g.mpz(int(gn))-(mask//(word(m)-1))*int(gm))//2 % mask
    assert folded == (-num*(mask//den)) % mask
    from_cycle = read(c, l, h, folded >> (n-h-r))

    start = process_time()
    hits = [j for j in range(l+1, h, 2)
            if g.powmod(3, c << (j-1), 1+(c << j)) == c << j]
    direct_time = process_time()-start
    assert hits == [j for j in range(l, h+1) if fmpz(1+(c << j)).is_prime()]
    expected = sum(1 << (h-j) for j in hits)
    assert expected == from_tail == from_cycle
    product = 1
    for j in hits:
        product *= 1+(c << j)
    assert product == den and gcd(mask, folded) == mask//den
    start_bit = preperiod(num, den)
    assert (h+r-6)*n < start_bit < t
    period = exact_period(den, c, h)
    print("c, l, h, hits, start, period, remote word, cyclic word",
          c, l, h, hits, start_bit, period, u, folded >> (n-h-r))
    return elapsed, direct_time, len(hits)


def hexagon(j, r):
    k = (j+r-2)//(2*r)
    return 2*(3*r*k*k+(r+2)*k+1)


def order_checks():
    """Test the small-product argument at actual primes of manageable size."""
    count = 0
    for c in (7, 13, 31, 43, 61, 127):
        r = c.bit_length()
        for j in range(c+1, 512):
            p = 1+(c << j)
            if g.powmod(3, c << (j-1), p) != p-1:
                continue
            assert fmpz(p).is_prime()
            period = exact_period(p, c, j)
            assert period % 2 == 0 and period >= hexagon(j, r)
            k = (j+r-2)//(2*r)
            products = {sign*pow(2, a, p)*pow(c, b, p) % p
                        for b in range(-k, k+1)
                        for a in range(-r*k, r*k+1) if abs(a+r*b) <= r*k
                        for sign in (-1, 1)}
            assert len(products) == hexagon(j, r)
            count += 1
    print("Distinct short-products checks", count)


def large_bounds():
    r = check_parameters(P, L, H)
    assert r == 7 and WIDTH == 2**27
    # n=P*2^H, so compare logarithmic magnitudes after canceling 2^H.
    assert P*(H+r-6) > 2**35
    assert P*(H+r+1) < 2**36
    assert H+35 == 466_410_566
    size = (WIDTH//2)*((H+L)//2+r)
    budget = H-48
    assert size+64+budget+1 < P*2**48
    assert budget == 466_410_483
    dyadic = hexagon(L+1, r)
    assert dyadic > P*2**47
    print("Offset lower exponent, flat term lower exponent, period lower bound, log2(D) ceiling",
          H+35, budget, dyadic, size)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    large_bounds()
    cases = [(c, l, h) for c in (7, 13, 31, 43, 61, 127)
             for l, h in ((5, 7), (9, 11), (9, 13)) if c << h <= 120_000]
    cases = [(c, l, h) for c, l, h in cases if l+1 >= c.bit_length()]
    results = [reduced(c, l, h) for c, l, h in cases]
    print("Windows, total Bernoulli and residue CPU s, direct CPU s, hits across windows",
          len(results), *(sum(col) for col in zip(*results)))
    order_checks()
