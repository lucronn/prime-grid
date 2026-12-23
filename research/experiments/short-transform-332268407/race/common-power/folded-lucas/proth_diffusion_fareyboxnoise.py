"""Count large-prime incidences under a final binary corruption step."""

from math import comb, gcd, log2
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_fareybudget import ATTEMPTS, LIMIT, MAX_BITS, local_product
from proth_diffusion_fareypool import FIRST, SIZE
from proth_diffusion_fareywindowradix import AC, Y_BITS


D_MAX = AC*(FIRST+6*(SIZE-1))**2
DRAWS = 1 << 100
BALANCED = (113, 125, 136, 147, 158, 169)
SMALL = (36, 47, 58, 70, 81, 92)


def shell(bits, count):
    """Numerator over 4**bits of the largest count atoms of a 1/4 flip law."""
    total = 0
    for weight in range(bits+1):
        take = min(comb(bits, weight), count)
        total += take*3**(bits-weight)
        count -= take
        if not count:
            break
    return total


def tree_checks():
    rng = Random(2026121901)
    checks = 0
    for bits in range(1, 9):
        for trial in range(8):
            atoms = [1]
            for _ in range(bits):
                children = []
                for mass in atoms:
                    a = rng.choice((1, 2, 3)) if trial else 1
                    children.extend((mass*a, mass*(4-a)))
                atoms = children
            running = 0
            for i, mass in enumerate(sorted(atoms, reverse=True), 1):
                running += mass
                ceiling = shell(bits, i)
                assert running <= ceiling
                if not trial:
                    assert running == ceiling
                checks += 1
            assert running == 4**bits
    print("Conditional tree prefixes checked", checks)


def separation():
    c = 5_318_702
    assert (c-1)**3 < D_MAX <= c**3
    assert 6*111+356 <= 1024
    for k, a, b in ((1024, 509, 510), (384, 189, 190)):
        assert 58*4**a+4**b <= 2**k
    for k, widths in ((1024, BALANCED), (560, SMALL)):
        bound = sum(4**h*c**(5-j) for j, h in enumerate(widths))**3
        assert bound <= 2**k
        # The AM-GM lower bound fails for one more bit under this certificate.
        assert 6**6 * D_MAX**5 * 4**(sum(widths)+1) > 4**k
        print("Parseval cutoff, bits, bound ratio", k, sum(widths), bound/2**k)


def archive():
    capacity = (MAX_BITS-1)//1024
    counts = capacity*SIZE
    print("Factors per label and incidences", capacity, counts)
    for bits, targets in ((1024, (289, 283, 213)), (1019, (287, 281, 211)),
                          (666, (141, 135, 69)), (848, (216, 210, 142))):
        terms = (shell(bits, counts), SIZE*shell(bits, capacity),
                 shell(bits, DRAWS*counts))
        for value, exponent in zip(terms, targets, strict=True):
            assert DRAWS*value*2**exponent < 4**bits
        logs = [round(log2(DRAWS*value)-2*bits, 5) for value in terms]
        print("Bits, common, separate and prior comparisons in log2", bits, logs)


def comparison():
    # Same split-prime product estimates as proth_diffusion_fareybudget.bounds.
    scale = (arb(4)/LIMIT).exp()/local_product()
    field = 2*arb.pi()/arb(232).sqrt()

    def gain(k):
        y = k*arb(2).log()
        e = arb(1).exp()
        direct = e*(2*y+8)*(field+16/((2*y+7)*e))
        error = 2400/y+arb(8)/(2**32-1)
        harmonic = y*field*(arb.const_euler()+error).exp()
        return scale*min(direct, harmonic)

    assert gain(166_096_435).log() < 17
    rate = ATTEMPTS*arb(1125)/10**10
    for k, bits, cap in ((1024, 666, "0.00025209"), (560, 384, "0.00013963"),
                         (384, 379, "0.00009700")):
        extra = 17*SIZE*DRAWS*(arb(3)/4)**bits
        result = rate*gain(k)+extra
        assert result < arb(cap)
        print("Model cutoff, hit term and total", k, extra.str(12), result.str(12))
    k = 192
    exceptional = (6*MAX_BITS+356)//k
    extra = arb(2)*SIZE*DRAWS*exceptional/2**k
    result = rate*gain(k)+extra
    assert extra < arb(2)**-41 and result < arb("0.000050439")
    print("Size-limited deterministic model", exceptional, extra.str(12), result.str(12))


def corrupt(center, widths, mask):
    output = []
    for value, bits in zip(center, widths, strict=True):
        output.append(value ^ (mask % (1 << bits)))
        mask >>= bits
    assert mask == 0
    return output


def evaluate(coeffs, weights):
    return sum(a*w for a, w in zip(coeffs, weights, strict=True))


def short_trial(name, p, center, weights, offset, seed):
    """Enumerate every 12-bit mask, then replay quarter flips on two centers."""
    widths = (12//len(center),)*len(center)
    good = {mask for mask in range(4096)
            if (offset+evaluate(corrupt(center, widths, mask), weights)) % p == 0}
    assert good == {0}
    rng = Random(seed)
    masks = [rng.getrandbits(12) & rng.getrandbits(12) for _ in range(8192)]
    exact = sum(m in good for m in masks)
    displaced = sum((m ^ 1) in good for m in masks)
    print("12-bit planted and one-bit displaced", name, exact, displaced)


def planted():
    # Actual exponent, known proper factor, one constant term.
    p = 26_132_819
    s = FIRST+6*25_829_808
    assert fmpz(p).is_prime() and (1+AC*s*s*pow(2, 6*Y_BITS, p)) % p == 0
    assert pow(2, 3*Y_BITS, p) == 31
    short_trial("actual", p, [(p << 12)-31], [1], 31, 2026121911)

    # Proth prime at a small representative. Shifting s by 6p makes p proper.
    y = 1 << 167
    s = FIRST+6*18
    p = 1+AC*s*s*y**6
    assert p.bit_length() == 1036 and 29*s*s < 32*y**6
    assert pow(3, (p-1)//2, p) == p-1
    shifted = s+6*p
    n = 1+AC*shifted**2*y**6
    assert n > p and n % p == 0
    rng = Random(2026121912)
    cases = [("scalar", [1], (1024,)),
             ("quadratic", [1, 4*shifted*y**3], (509, 510)),
             ("sextic", [y**j for j in range(6)], (111,)*6),
             ("balanced", [y**j for j in range(6)], BALANCED)]
    for i, (name, weights, widths) in enumerate(cases):
        center = [2**1400+rng.getrandbits(1400) for _ in weights]
        center[0] -= evaluate(center, weights) % p
        assert gcd(n, evaluate(center, weights)) == p
        short_trial(name, p, center, weights, 0, 2026121913+i)
        bits = sum(widths)
        successes = 0
        for trial in range(1024):
            mask = rng.getrandbits(bits) & rng.getrandbits(bits)
            value = evaluate(corrupt(center, widths, mask), weights)
            hit = value % p == 0
            assert hit == (mask == 0)
            if trial % 67 == 0:
                assert hit == (gcd(n, value) % p == 0)
            successes += hit
        print("Full window, trials, planted hits", name, 1024, successes)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 100
    start = process_time()
    tree_checks()
    separation()
    archive()
    comparison()
    planted()
    print("Total CPU seconds", round(process_time()-start, 6))
