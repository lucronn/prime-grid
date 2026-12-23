"""First-error bounds for a reused midpoint table and ordinary linear squares."""

from fractions import Fraction as F
from math import factorial, isqrt, log, log10, prod


M = 8_304_820
B = 1 << 40
D = 1 << 24
SQUARES = 2_200_000 * 332_192_807
UNION = 4 * SQUARES * (2*M+1)  # both signs, at most two integer lifts


def field_products():
    fields = [p for p in range(1+D, 2**32, D)
              if all(p % q for q in range(3, isqrt(p)+1, 2))]
    narrow = [p for p in fields if p < 2**31][::-1]
    wide = [p for p in fields if p >= 2**31][::-1]
    assert len(fields) == 24 and len(narrow) == 10
    print("narrow", narrow[:3], "wide", wide[:3])
    return [prod(narrow[:3-w]+wide[:w]) for w in range(4)]


def exponent(cap, bits, mode):
    """The threshold cap is in unscaled coefficient units, before dividing by B²."""
    eps = F(1, 2**(bits+1))
    unit = F(1, B)
    assert 2*unit <= eps
    bias = (eps+unit)**2
    nu = F(1, 4)+bias
    extra = 2*eps*(F(1, 2)+bias)+eps**2
    ambiguity = {"fixed": 0, "spaced": F(1, 2), "broad": 1}[mode]
    mean = bias+ambiguity*extra
    worst = bias if mode == "fixed" else bias+extra
    delta = 2*unit+unit**2
    top = F(258*(B+1)+129**2, B**2)
    threshold = cap/B**2-1-top-M*(mean+delta)
    if threshold <= 0:
        return F(0)
    return threshold**2 / (4*M*nu**2+F(4, 3)*(1+worst)*threshold)


def endpoints(base, bits):
    """Enumerate one-step signed representatives, using both predecessor carries."""
    half = base//2
    count = 2**bits
    eps = F(1, 2*count)
    assert base*eps >= 2
    midpoints = [(2*i+1)*base//(2*count) for i in range(count)]
    predecessors = set()
    for prev in range(base):
        allowed = {e for incoming in (-1, 0) for e in (-1, 0)
                   if -half-1 <= prev+base*e-incoming <= half}
        assert (len(allowed) == 2) == (half-2 <= prev <= half)
        predecessors.add(tuple(sorted(allowed)))
    assert all(not (half-2 <= base-t-1 <= half) for t in midpoints)
    ambiguous = 0
    for h in range(base):
        for carries in predecessors:
            mid, radius, second = [], [], []
            for t in midpoints:
                envelope = {(h+t-incoming)//base for incoming in carries}
                actual = {(h+base*e-incoming+t)//base-e
                          for e in (-1, 0) for incoming in carries
                          if -half-1 <= h+base*e-incoming <= half}
                assert actual == envelope <= {0, 1}
                lo = h-base*max(envelope)
                hi = h-base*min(envelope)
                mid.append(lo+hi)
                radius.append(hi-lo)
                second.append(max(lo**2, hi**2))
                ambiguous += lo != hi
            bias = eps+F(1, base)
            scale = 2*base*count
            assert abs(sum(mid)) <= scale*bias
            assert sum(radius) <= scale*eps
            assert sum(map(abs, mid)) <= scale*(F(1, 2)+bias**2)
            assert sum(second) <= base**2*count*(F(1, 4)+bias**2)
    assert ambiguous == count


def replay():
    assert M % 2 == 0 and 2*M+1 < D and 40*M+8 == 332_192_808
    assert 255+F(B+2, B-1) < 257 and UNION < 10**23
    # Positive Taylor terms certify ln(10) < 2.303 for integer comparisons.
    log_cap = F(2303, 1000)
    assert sum(log_cap**j/factorial(j) for j in range(12)) > 10
    for base in (16, 32, 64):
        for bits in range(1, base.bit_length()-2):
            endpoints(base, bits)
    print("queue terms", UNION, "endpoint controls passed")
    print("wide, lift, history | first k at h>=125 | first k certified <1e-8, h, log10 bound")
    for w, q in enumerate(field_products()):
        for parity in (False, True):
            cap = F(q, 1 if parity else 2)
            for mode in ("fixed", "broad", "spaced"):
                bounds = [exponent(cap, k, mode) for k in range(1, 14)]
                assert all(a <= b for a, b in zip(bounds, bounds[1:]))
                first = next((k for k, h in enumerate(bounds, 1) if h >= 125), None)
                safe = next((k for k, h in enumerate(bounds, 1) if h > 31*log_cap), None)
                h = bounds[(safe or 13)-1]
                score = log10(UNION)-float(h)/log(10)
                print(w, "parity" if parity else "center", mode, "|", first, "|",
                      safe, f"{float(h):.5f}", f"{score:.5f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    replay()
