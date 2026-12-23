"""Bounds for sampling eight-form witnesses globally or within a random line."""

from flint import arb, ctx

from grid_sphere_aligned import HIGH, LIMIT, LOW, RESIDUE_BITS, START_BITS, WIDTH
from grid_sphere_overlap import (
    CUTOFF_BITS,
    GROUP,
    SMOOTH_LIMIT,
    character_sums,
    local_product,
    signatures,
)

CUTOFF = 80_000_000
ROOT_BITS = HIGH // 2
SPAN = RESIDUE_BITS + START_BITS - 1
SIEVE = SPAN - 2000
DRIFT = 263_000
EXTRA = "0.095"


def euler_constants():
    """Bounds valid on 1 < s <= 1 + 6e-8 for the regular Euler factors."""
    bins, split, other = signatures(smooth=True)
    delta = arb("6e-8")
    size = SMOOTH_LIMIT
    log_size = arb(size).log()
    assert arb(LIMIT).log() * (1 + arb(LIMIT).log()) < 300
    lower = upper = local_product(split, other)
    for partial, conductor, removed in character_sums(bins):
        scale = arb(conductor).sqrt() * (1 << removed)
        tail = scale * (1 + arb(conductor).log()) * log_size / size
        assert log_size * (1 + log_size) + tail < 330
        value = arb(partial) / size**2
        error = (5 * scale + 1) / size + 330 * delta
        assert value > error
        lower *= value - error
        upper *= value + error
    # Omitted nonsplit local factors, and variation of the small Euler product.
    low = lower.log() - arb(129) / 65535
    high = upper.log() + 300 * GROUP * delta
    print("Regular log-product lower and upper", low, high)
    assert low > arb("-3.67") and high < arb("-3.04")


def orientation_bound():
    """Lower bound on the total mass of distinct simultaneous primitive choices."""
    a = CUTOFF
    end = HIGH - 1
    rate = arb(3) / a
    delta = rate / arb(2).log()
    assert delta < arb("6e-8")
    assert arb(33024) / LIMIT < arb(".004")
    low = arb("-3.674").exp() / delta
    high = arb("-3.04").exp() * (1 + 4 / delta)
    assert GROUP * 1025 < DRIFT and GROUP * (3 + arb(end) / LIMIT) < DRIFT
    tail = 16 * (-3 * rate * end / 4).exp() * high
    integral = (1 / rate + DRIFT + rate * DRIFT**2 / 2) * (a + DRIFT) / (a - DRIFT) ** 2
    mass = (low - tail) / integral
    print("Weighted harmonic mass floor", mass)
    assert mass > 1_360_000
    assert 1 + a * arb(2).log() < 2**26
    assert (HIGH + a) // 2 + 82 + 26 * GROUP + 23 < SPAN - 1000
    assert HIGH - a > a and LOW - a > a
    assert mass * arb(".9999998") - arb(2) ** -1000 > 1_350_000
    assert (1 - arb(1) / 1_350_000) ** 935_748 > arb(".5")


def extra_bound():
    """Uniform upper bound for the expected number of composite positions per line."""
    a, b, ell = CUTOFF, ROOT_BITS, SIEVE
    log_two = arb(2).log()
    delta = 1 / (b * log_two)
    assert delta < arb("6e-8")
    log_h = ((1 + 1 / delta).log() - arb("3.04")) / GROUP
    limit = (log_h + arb(1) / GROUP + arb(1025) / b).exp()
    print("Split harmonic upper bound", limit)
    h = arb("1.067")
    assert limit < h and 2 * a < b and ell / 2 < b
    assert 2 * (SPAN - 82 - 23 - 1000) > HIGH + a
    coefficient = WIDTH * arb("28.395065") / log_two
    k = LOW - 1
    small = coefficient / k * (h - 1 + h * (arb(a) / GROUP + 1025) / (k - a))
    integral = (arb(b) * (ell - a) / (a * (ell - b))).log() / (GROUP * ell)
    central = 2 * coefficient * h**2 * (integral + arb(1025) / (a * (ell - b)))
    print("Small cofactor, central divisor, sum", small, central, small + central)
    # Additional labels from excluded primes to even powers in ordinary counts.
    assert 80 + 2 * CUTOFF_BITS + 23 < SPAN - 4000
    assert ROOT_BITS + 23 < SPAN - 1000
    imprimitive = arb("3.504") * arb("1.076e-8") + WIDTH * arb(2) ** -80
    assert small + central + imprimitive + arb(2) ** -100 < arb(".094318")
    assert arb(".094318") < arb(EXTRA)


def schedule(length, lines, miss="0"):
    """Allow one arbitrary positive match per fresh line, including all ties."""
    fraction = arb(length) / WIDTH
    prime = fraction * (arb(".9999998") - fraction / 2) - arb(miss)
    bad = fraction * arb(EXTRA)
    assert prime > bad
    success = (1 - bad / prime) * (1 - (1 - prime) ** lines)
    print(
        "Line length, draws, positions, miss allowance, selection floor",
        length,
        lines,
        length * lines,
        miss,
        success,
    )
    return success


def bounds():
    ctx.prec = 160
    assert WIDTH * arb("28.3950646877") / (HIGH * arb(2).log()) - arb(2) ** -100 > arb(
        ".9999998"
    )
    assert WIDTH * arb("28.3950646982") / (LOW * arb(2).log()) + arb(2) ** -100 < 1
    euler_constants()
    orientation_bound()
    extra_bound()
    assert schedule(1 << 16, 100) > arb(".50145")
    assert schedule(1 << 20, 7) > arb(".53402")
    assert schedule(1 << 20, 7, ".009") > arb(".50248")
    assert schedule(3_600_000, 2) > arb(".50171")


if __name__ == "__main__":
    bounds()
