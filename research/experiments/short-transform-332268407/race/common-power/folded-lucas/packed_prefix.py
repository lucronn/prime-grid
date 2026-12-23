"""Rational reconstruction from one packed block of prescribed CRT sign replies."""

import ctypes as ct
from fractions import Fraction
from hashlib import sha256, shake_256
import json
from math import comb, gcd
from pathlib import Path
import sys
from time import perf_counter, process_time

import flint
from flint import arb, ctx, fmpz

from prefix_factor import HERE, simulate
from square_state import RANKING


def load_flint():
    """Bind FLINT's continued-fraction interval routine from the local macOS wheel."""
    if flint.__FLINT_VERSION__ != "3.6.0" or ct.sizeof(ct.c_long) != 8:
        raise RuntimeError("This replay uses the FLINT 3.6.0 64-bit macOS ABI")
    dylibs = Path(flint.__file__).parent / ".dylibs"
    library = ct.CDLL(str(dylibs / "libflint.24.0.dylib"))
    pointer = ct.c_void_p
    for name, output, inputs in [
        ("fmpq_init", None, [pointer]),
        ("fmpq_clear", None, [pointer]),
        ("fmpq_set_str", ct.c_int, [pointer, ct.c_char_p, ct.c_int]),
        ("fmpq_canonicalise", None, [pointer]),
        ("fmpq_simplest_between", None, [pointer, pointer, pointer]),
        ("fmpq_get_str", pointer, [pointer, ct.c_int, pointer]),
        ("flint_free", None, [pointer]),
    ]:
        routine = getattr(library, name)
        routine.argtypes = inputs
        routine.restype = output
    return library


LIB = load_flint()
FINAL_BITS = 18_000_001


def simplest_denominator(prefix, width):
    """Return the least denominator in the closed dyadic prefix interval."""
    if width < 1 or not 0 <= prefix < (1 << width):
        raise ValueError("invalid dyadic prefix")
    # fmpq consists of two signed FLINT words. FLINT owns the limb storage.
    rational = ct.c_long * 2
    left, right, result = rational(), rational(), rational()
    for value in (left, right, result):
        LIB.fmpq_init(value)
    try:
        denominator = format(1 << width, "x")
        for target, number in [(left, prefix), (right, prefix+1)]:
            text = f"{number:x}/{denominator}".encode("ascii")
            if LIB.fmpq_set_str(target, text, 16) != 0:
                raise ValueError("FLINT rejected a dyadic endpoint")
            LIB.fmpq_canonicalise(target)
        LIB.fmpq_simplest_between(result, left, right)
        output = LIB.fmpq_get_str(None, 16, result)
        if not output:
            raise MemoryError("FLINT returned a null rational string")
        try:
            text = ct.string_at(output)
        finally:
            LIB.flint_free(output)
        return int(text.partition(b"/")[2] or b"1", 16)
    finally:
        for value in (left, right, result):
            LIB.fmpq_clear(value)


def invert_transitions(signs, width):
    """A one bit marks a negative cosine. Prefix XOR gives the binary digits."""
    if width < 2 or signs < 0 or signs.bit_length() >= width:
        raise ValueError("expected at most width-1 packed sign bits")
    prefix = signs
    offset = 1
    while offset < width:
        prefix ^= prefix >> offset
        offset *= 2
    return prefix


def read_denominator(b, signs):
    prefix = invert_transitions(signs, 2*b)
    return simplest_denominator(prefix, 2*b)


def verified_factor(p, b, denominator):
    if not 1 < denominator < (1 << b) or p <= b:
        return None
    d = fmpz(denominator)
    divisor = (pow(fmpz(2), p, d) - 1).gcd(d)
    return int(divisor) if divisor > 1 else None


def controls():
    checked = 0
    for b in range(2, 8):
        scale = 1 << (2*b)
        for q in range(3, 1 << b, 2):
            for u in range(1, (q+1)//2):
                if gcd(u, q) != 1:
                    continue
                word = scale*u//q
                signs = word ^ (word >> 1)
                d = read_denominator(b, signs)
                center = Fraction(2*word+1, 2*scale)
                assert center.limit_denominator(1 << b).denominator == d == q
                checked += 1
    assert read_denominator(8, 0) == 1
    assert verified_factor(127, 8, 17) is None
    archived = json.loads((HERE/"prefix_factor.json").read_bytes())["archive"]
    b = archived["bound_bits"]
    for row in archived["rows"]:
        p, q, s = row["p"], row["factor"], row["s"]
        replies = simulate(p, q, b, s, 2*b)
        assert replies.startswith(row["signs"])
        bits = int(replies.replace("+", "0").replace("-", "1"), 2)
        d = read_denominator(b, bits)
        assert verified_factor(p, b, d) == q
    return dict(small_fractions=checked, archive=len(archived["rows"]), archive_signs=2*b-1)


def known_split(b, multiplier):
    """Construct the replies for the prescribed split q=2^b-1, p=multiplier*b."""
    q = (1 << b)-1
    length = (b+7)//8
    raw = shake_256(b"test-signs-20261216").digest(length)
    s = int.from_bytes(raw, "big") >> (8*length-b)
    assert fmpz(q).gcd(fmpz(s)) == 1 and gcd(multiplier, q) == 1
    # The complementary factor is congruent to the multiplier modulo q.
    k = 2*s*pow(q % multiplier, -1, multiplier) % multiplier
    a = ((k*q-2*s)//multiplier) % q
    assert (multiplier*a+2*s) % q == 0
    a = min(a, q-a)
    prefix = (a << b) + a
    signs = prefix ^ (prefix >> 1)
    return signs


def stages():
    bits = 84
    while bits < FINAL_BITS:
        bits = min(2*bits, FINAL_BITS)
        yield bits


def timed_split(b, multiplier, staged=False):
    p = multiplier*b
    signs = known_split(b, multiplier)
    start = perf_counter()
    widths = list(stages()) if staged else [b]
    for width in widths:
        before = perf_counter()
        d = read_denominator(width, signs >> (2*(b-width)))
        decoded = perf_counter()
        factor = verified_factor(p, width, d)
        if width < b:
            assert factor is None
    finished = perf_counter()
    assert factor == d == (1 << b)-1
    data = signs.to_bytes((2*b-1+7)//8, "big")
    print(f"b={b}, all stages {finished-start:.4f} s, "
          f"last recover {decoded-before:.4f} s, last gcd {finished-decoded:.4f} s")
    return dict(b=b, constructed_exponent=p, stages=len(widths), signs=2*b-1, bytes=len(data),
                signs_sha256=sha256(data).hexdigest(), verified_denominator_bits=d.bit_length())


def cross_check(pool, tests, odds, cap, expected_length, miss, tail):
    """Sum first successes by survivor rank and bound overruns from the exact length law."""
    widths = [84, *stages()]
    fractions = [arb(83)/(b-1) for b in widths]
    reach = fractions[-1]
    success = 1/(odds*reach)
    at_least = arb(1)
    chance = arb(0)
    for i in range(tests):
        count = comb(pool, i)
        at_least -= count*reach**i*(1-reach)**(pool-i)
        chance += at_least*success*(1-success)**i
    assert abs(chance+miss-1) < arb(2)**-100
    moment = mean = arb(0)
    for i in range(1, len(widths)):
        probability = fractions[i-1]
        if i < len(widths)-1:
            probability -= fractions[i]
        length = 2*widths[i]-1
        mean += probability*length
        moment += probability*(arb("15e-9")*(length-cap)).exp()
    assert abs(mean-expected_length) < arb(2)**-100
    assert moment**pool < tail


def budget():
    lead = json.loads(RANKING.read_bytes(), parse_float=str)["leaders"][0]
    timing = json.loads((RANKING.parent/"cuda/summary.json").read_bytes(), parse_float=str)
    assert lead["p"] == 337223773 and lead["bits"] == 84
    odds = arb(lead["odds_denominator"])
    days = arb(timing["days"])
    cutoff = 1+83*odds*(1-(-arb(2).log()/13).exp())
    infinite_pool_bits = int(cutoff.ceil().unique_fmpz())
    assert infinite_pool_bits == 9617859

    # An independent modeled pool. All primes pass every hypothetical screen.
    pool = 1_800_000
    tests = 8
    reach = arb(1)
    first = second = attempts = arb(0)
    previous = 0
    for bits in stages():
        length = 2*bits-1
        first += reach*(length-previous)
        second += reach*(length**2-previous**2)
        attempts += reach
        reach = arb(83)/(bits-1)
        previous = length

    # Average the miss probability over the random number of available survivors.
    miss_one = 1-1/(odds*reach)
    miss = miss_one**tests
    mass = (1-reach)**pool
    for i in range(tests):
        miss += mass*(miss_one**i - miss_one**tests)
        mass *= (pool-i)*reach/((i+1)*(1-reach))

    # Bernstein on total replies. Deduct all overruns even if discovery succeeds.
    cap = 3500
    extra = cap-first
    variance = second-first*first
    tail = (-pool*extra*extra/(2*(variance+previous*extra/3))).exp()
    seconds = (365-(tests+1)*days)*86400/pool
    assert 1-miss-tail > arb("0.50")
    cross_check(pool, tests, odds, cap, first, miss, tail)

    def up(x, scale=1):
        return int((x*scale).ceil().unique_fmpz())

    return dict(infinite_pool_13_test_bits=infinite_pool_bits, candidates=pool,
                tests=tests, verification_test_allowance=1, cutoff=FINAL_BITS,
                mean_replies_ceiling=up(first), expected_attempts_thousandths=up(attempts,1000),
                cap_per_candidate_on_average=cap, total_cap=pool*cap,
                success_ppm_floor=-up(miss-1,10**6), overrun_ppm_ceiling=up(tail,10**6),
                after_cap_success_ppm_floor=-up(miss+tail-1,10**6),
                seconds_millis_floor=-up(-seconds,1000), replies_per_second_ceiling=up(cap/seconds))


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--small"]):
        raise SystemExit("enable assertions, use --record initially or --small for controls")
    ctx.prec = 192
    cpu = process_time()
    small, model = controls(), budget()
    print(small, model, flush=True)
    examples = [timed_split(65536, 37)]
    if sys.argv[1:] == ["--small"]:
        return
    examples.append(timed_split(model["infinite_pool_13_test_bits"], 37))
    examples.append(timed_split(FINAL_BITS, 19, staged=True))
    print(f"Full replay CPU time {process_time()-cpu:.3f} s")
    result = dict(controls=small, model=model, known_split=examples)
    path = HERE/"packed_prefix.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result


if __name__ == "__main__":
    main()
