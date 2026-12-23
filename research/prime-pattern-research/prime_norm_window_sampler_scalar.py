"""Bounds on unweighted counters for supplied prime-screen events."""

from math import comb, factorial
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from prime_norm_prefix import H
from prime_norm_window_sampler_bulk import START_BITS
from prime_norm_window_sampler_cubicgate import PLANS, selection_bound
from prime_norm_window_sampler_mix import LIMIT, MESH, SCALE
from prime_norm_window_sampler_occupancy import V_MAX, V_MIN, interval
from prime_norm_window_sampler_project import LEVEL, SLOTS
from prime_norm_window_sampler_thin import errors, plan, shifts

TRIES = 4096
SEGMENTS = 168
WIDTH = 2**16


def sample(bits, rng):
    ceiling = 1 << bits
    for attempt in range(1, TRIES+1):
        q = rng.getrandbits(bits)
        u = rng.getrandbits(bits)
        if u < q and q > ceiling//8 and fmpz(q).is_prime():
            return q, attempt
    raise RuntimeError("rejection budget exhausted")


def weighted_bound(bits, mean):
    two = arb(2)
    ratio = (1/arb(bits)-arb("1.25506")*65/(128*(bits-3)))/two.log()
    assert 0 < ratio < 1
    mass = two**(2*bits)*ratio
    abort = (1-ratio)**TRIES
    assert abort < two**-80
    print("bits, minimum mass, rejection budget bytes, abort, false rate",
          bits, float(mass), bits*TRIES//4, float(abort), float(mean/mass))
    return mean/mass, abort


def first_wrap(start, end, modulus):
    """A nonempty first band contains only prime hits. Charge its first wrap."""
    assert 20 <= start < end <= 2*start
    two = arb(2)
    if modulus*start >= H:
        return arb(0)
    a, b = start*two.log(), end*two.log()
    weight = ((b+1/(2*b))/(a-1/(2*a))).log()
    j = min(modulus, (START_BITS-256)//end)
    assert 1 <= j <= modulus
    return (weight**j/factorial(j)+two**(j*end-START_BITS))/comb(modulus, j)


def band_bound(modulus):
    start = 26
    risk = arb(0)
    bands = 0
    while start < LEVEL:
        end = min(2*start, LEVEL)
        risk += first_wrap(start, end, modulus)
        start = end
        bands += 1
    return bands, risk


def compare():
    table = errors()
    short = plan(LEVEL, SEGMENTS, table, shifts())
    total = SEGMENTS*WIDTH
    parameters, = [row for row in PLANS if row[1] == SLOTS]
    base, mixed, lo, _ = selection_bound(*parameters)
    two = arb(2)
    a = LEVEL*two.log()
    cell = LIMIT*MESH//LEVEL-MESH
    relative = arb(int(table[0][cell]))/SCALE
    rate = (1+relative)*(-arb.const_euler()).exp()/(arb(V_MIN)*(a-1/(2*a)))
    rate += two**(LIMIT+90-START_BITS)
    single = base+mixed*SLOTS*(rate-lo+two**-180)
    mean = arb(V_MAX)*(a+251)+two**(LEVEL-START_BITS)
    assert single > arb(".50886302") and mean < 870224
    print("exact single, exact short, mean upper", float(single), float(short), float(mean))

    def floors(false, abort=0):
        return single+mixed*SLOTS*false-abort, short-total*false-abort

    for bits in (26, 27, 29, 30):
        false, abort = weighted_bound(bits, mean)
        one, many = floors(false, abort)
        assert one > arb(".5")
        if bits >= 29:
            assert many > arb(".5")
        print("single, short lower", float(one), float(many))

    for bits in (45, 46, 51, 52, 53):
        one, many = floors(mean/two**bits)
        if bits == 46:
            assert one > arb(".5")
        if bits == 52:
            assert many > arb(".5")
        print("fixed bits, single, short lower", bits, float(one), float(many))

    for modulus in (8, 11, 13, 16, 17):
        bands, risk = band_bound(modulus)
        one, many = floors(risk)
        print("bands, modulus, wrap upper, single, short lower",
              bands, modulus, float(risk), float(one), float(many))
        if modulus == 16:
            assert bands == 21 and many > arb(".5")
        if modulus in (13, 17):
            columns = 7 if modulus == 13 else 9
            # Independent 128-bit words on the diagonals of a Toeplitz matrix.
            tape_loss = (columns+bands-1)*modulus/two**128
            projection = interval(26)[1]/modulus**columns
            one, many = floors(risk+projection, tape_loss)
            assert one > arb(".5")
            if modulus == 17:
                assert many > arb(".5")
            print("field, projections, degree, single, short lower", modulus, columns,
                  columns*(modulus-1), float(one), float(many))


def controls():
    """Count accepted random words and weighted collision events exactly at small size."""
    checks = 0
    for bits in range(4, 9):
        high = 2**bits
        weights = {}
        for q in range(high):
            if q > high//8 and fmpz(q).is_prime():
                weights[q] = sum(u < q for u in range(high))
        assert all(value == q for q, value in weights.items())
        for count in range(1, 4097):
            lost = sum(weight for q, weight in weights.items() if count % q == 0)
            assert lost <= count
            checks += 1
    print("integer weight controls", checks)

    for bits in (26, 30):
        before = process_time()
        rng = Random(31_000_000+bits)
        draws = [sample(bits, rng) for _ in range(256)]
        elapsed = process_time()-before
        assert all((1 << (bits-3)) < q < 1 << bits for q, _ in draws)
        print("sampler bits, attempts, max, CPU seconds per draw", bits,
              sum(n for _, n in draws), max(n for _, n in draws), elapsed/len(draws))


if __name__ == "__main__":
    with ctx.workprec(192):
        compare()
    controls()
