"""Exact exponent head and shifted witness for the d=484 phase benchmark."""

from collections import Counter
from random import Random

from flint import arb, ctx

from gfn_discovery_parity_check import N, Plan, output_limit, recover, square, value
from gfn_discovery_parity_kernel import plan
from gfn_dither_device import initializer


WARM = 28
MIXED = 33
PLAIN = 32
HEAD = 1+WARM+36*MIXED


def exponent_head(p: Plan):
    """Enclose the leading bits by integer shifts, then check with ball arithmetic."""
    assert p.d == 484 and p.radix == 4*121*p.s
    assert 11**10 < 1 << 37 <= 11**11
    # C^N / (2 S² 11^11) = 2^(2N-1) (121 S)^(N-2) / 11^7.
    # Keep a common scale 2^excess and round outwards after each multiply.
    low = high = 1
    excess = 0
    for bit in bin(N-2)[2:]:
        multiplier = 121*p.s if bit == "1" else 1
        low = low*low*multiplier
        high = high*high*multiplier
        trim = max(0, high.bit_length()-HEAD-128)
        low >>= trim
        high = -(-high >> trim)
        excess = 2*excess+trim
    drop = (low//11**7).bit_length()-HEAD
    assert drop > 0
    prefix = (low//11**7) >> drop
    assert prefix == (high//11**7) >> drop
    mixed = excess+drop+HEAD-1
    assert mixed == 328_310_587 and 2*N-1 == 4_194_303

    with ctx.workprec(HEAD+160):
        height = N*arb(p.radix).log()
        log_two = arb(2).log()
        total = (height-arb(2*p.s**2*11**11).log())/log_two
        assert total.floor().unique_fmpz() == mixed+2*N-1
        top = ((total-total.floor()+HEAD-1)*log_two).exp()
        assert top.floor().unique_fmpz() == prefix
        # The unreduced witness power first reaches full width at warm-up step 28.
        warm = prefix >> (HEAD-1-WARM)
        assert (warm >> 1)*arb(3).log() < height < warm*arb(3).log()

    bits = bin(prefix)[2:]
    assert len(bits) == HEAD and warm == 0x15E064A8
    assert bits[1:1+WARM].count("1") == 11 and bits[1+WARM:].count("1") == 604
    return bits


def witness(p: Plan):
    """All digits except the last vanish. Multiplying by d recovers 3."""
    last = -3*p.s
    assert p.d*last == -3*p.radix and last & 1
    words = [last*scale % q for q, _, _, scale in p.fields]
    assert words[:5] == [0]*5 and all(words[5:])
    for w, (q, _, _, scale) in zip(words, p.fields, strict=True):
        assert w*pow(scale, -1, q) % q == last % q
    return words, last & 1


def schedule(p=None):
    p = plan() if p is None else p
    words, bit = witness(p)
    return f"""
constexpr char exponent_bits[] = "{exponent_head(p)}";
constexpr U witness[] = {initializer(words)};
constexpr uint8_t witness_parity = {bit};
"""


def controls(p=None):
    """Compare both benchmark branches against integer powers in a short ring."""
    p = plan() if p is None else p
    bits = exponent_head(p)
    words, bit = witness(p)
    n = 32
    modulus = p.radix**n+1
    bounds = {q: output_limit(q) for q, *_ in p.fields}
    stats, rng = Counter(), Random(20261221335)
    mixed = bits[1+WARM:1+WARM+MIXED]
    for suffix, last_draw in ((mixed, 1212), ("0"*PLAIN, 1220)):
        digits = [0]*(n-1)+[-3*p.s]
        image = [[0]*(n-1)+[w] for w in words]
        parity = [0]*(n-1)+[bit]
        assert p.d*value(digits, p.radix) % modulus == 3
        draws = [rng.randrange(8192)*8+4 for _ in range(n)]
        # Adjacent legal draws on opposite sides of 9/484. Exercise the
        # negative wrap from the only nonzero predecessor in the first step.
        draws[-1] = last_draw
        exponent = 1
        for index, step in enumerate(bits[1:1+WARM]+suffix, 1):
            factor = 3 if step == "1" else 1
            raw = square(digits)
            diagonal = [0 if i & 1 else parity[i//2] ^ parity[i//2+n//2] for i in range(n)]
            assert diagonal == [x & 1 for x in raw]
            inverse = recover(raw, image, p.fields, bounds, rng, stats)
            rows = [p.transport(row, b, stats) for row, b in zip(inverse, diagonal, strict=True)]
            outputs = p.project(rows, raw, draws, factor, stats)
            digits, parity, image = p.emit(outputs, factor, stats)
            exponent = 2*exponent+int(step)
            assert parity == [x & 1 for x in digits]
            assert p.d*value(digits, p.radix) % modulus == pow(3, exponent, modulus)
            if index == 1:
                wrap = int(last_draw*p.d < 9*65536)
                assert digits == [wrap]+[0]*(n-2)+[(p.d*wrap-9)*p.s]
            if index == WARM:
                assert exponent == 0x15E064A8
        assert exponent == int(bits[:1+WARM]+suffix, 2)
    print("Mixed and plain steps, prefix, triples, short inverse words",
          MIXED, PLAIN, hex(int(bits[:1+WARM], 2)), bits[1+WARM:].count("1"),
          stats["inverse words"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact arithmetic checks")
    controls()
