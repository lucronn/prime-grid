"""Can adaptive polynomial phase words supply fresh votes on a TF32 survivor?"""

from fractions import Fraction as F
from math import factorial
from random import Random
from time import process_time

from prime_norm_window_sampler_cubic import polynomial
from prime_norm_window_sampler_observe import H, LOG_LO, START_BITS, TF25_BITS, upward
from prime_norm_window_sampler_occupancy import BLOCKS, SLOTS, WIDTH


WORD = 64
SIDE_BITS = 500_000
REPEATS = 48
RATIO = F("34.212225715625")
WHEEL_BITS = 113_000_000


def lift_budget(probes, slope_count, word_cost, residue_bits, length, loss, extra=0):
    """Logarithmic slack for the absolute exception count, including all leaves."""
    rank = 1+slope_count*probes
    leaves = (BLOCKS-1).bit_length()+residue_bits+SIDE_BITS+extra+(rank-1)*word_cost
    charge = rank*(4+length+loss+4*(rank-1).bit_length())
    slack = START_BITS-1-leaves-charge
    assert slack > 100_000
    return rank, slack


def ceilings():
    assert H % 2 == 0 and SLOTS < 2**24
    assert 2*WIDTH*sum((BLOCKS-1)**j for j in range(4)) < 2**41
    assert 110_730_949+3+2**21 < WHEEL_BITS
    # Use the existing lower product endpoint A > .6244.
    assert F(".6244")*sum(F(".471")**j/factorial(j) for j in range(10)) > 1
    assert F(".471")+F(2**32, 2**256) < F(".472")
    for name, count, slopes, bits, residue, extra in (
            ("one slot", 2250, 1, WORD, H//2, 0),
            ("grid", 220, 9, 136, H//2, 0),
            ("grid TF25", 16, 9, 136, H//2, TF25_BITS),
            ("grid wheel cube", 4300, 1, 92, WHEEL_BITS, 0)):
        rank, slack = lift_budget(REPEATS*count, slopes, bits, residue, 256, 80, extra)
        print(name, "probes per vote, rank, slack", count, rank, slack)

    rate = 2*RATIO/(256*LOG_LO)
    odds = rate/(F(".528")-rate)
    p = odds*F(2, 3)**REPEATS+F(1, 2**79)*F(5, 3)**REPEATS
    assert rate < F(".385608") and odds < F("2.709")
    assert SLOTS*p < F(".09394") and p < F(1, 2**24)
    print("prime rate on a line, odds, per-slot and whole-grid ceilings",
          upward(rate), upward(odds), upward(p, 18), upward(SLOTS*p))

    for count, length in ((1, 5_200_000), (128, 45_000), (6400, 660)):
        rank, slack = lift_budget(count, 9, 136, H//2, length, 40)
        three = 3*(2*RATIO/(length*LOG_LO)+F(1, 2**40)+F(1, 2**100_000))
        print("pre-TF probes, rank, slack, three guesses", count, rank, slack, upward(three))
        assert three < F(".448708")


def lifted_words():
    """Check nine common slopes, changing wraps and a second adaptive polynomial."""
    mod, offset, stride = 61, 5, 6
    starts = [0, 19, 23, 51]
    steps = [3, 12, 59, 41]
    q = 16
    dyadic = q*q
    cube = stride**3
    words = wraps = 0
    choices = set()
    for a in range(mod):
        z, low = divmod(a, q)
        for j in range(6):
            cut, x = divmod(a+polynomial(starts, j), mod)
            wrap, y = divmod(polynomial(steps, j), mod)
            for i in range(7):
                n = offset+stride*(x+i*y)
                weights = (1, j, j*j, j**3, i, i*j, i*j*j, i*j**3, cut+i*wrap)
                basis = (offset+stride*low, *(stride*c for c in starts[1:]+steps), -stride*mod)
                base = sum(c*t for c, t in zip(basis, weights))
                assert base+stride*q*z == n
                b, c = -31, 17
                for _ in range(2):
                    slopes = [2*c*x for x in basis]
                    slopes[0] += b
                    residues = [v*stride*q*z % dyadic for v in slopes]
                    lifted = 7+b*base+c*base*base+sum(t*r for t, r in zip(weights, residues))
                    assert lifted % dyadic == (7+b*n+c*n*n) % dyadic
                    choice = (lifted % dyadic) >> 6
                    choices.add(choice)
                    b, c = 3*choice-11, 7*choice+1
                    words += 1

                # The isolated and common-slope lifts also allow degree five.
                poly = [13, -5, 2, 0, -7, 3]
                derivative = [k*poly[k] for k in range(1, len(poly))]
                direct = polynomial(poly, n)
                single = polynomial(poly, base)+stride*q*z*polynomial(derivative, base)
                assert single % dyadic == direct % dyadic
                displacement = stride**2*(a//stride)
                shared = polynomial(poly, n-displacement)+displacement*polynomial(derivative, offset)
                assert shared % cube == direct % cube
                wraps += bool(cut or wrap)
                words += 2
    assert choices == set(range(4))
    print("lifted residues, wrapped slots, branches", words, wraps, len(choices))


def leading_words(first, difference, second, width, keep=192, word=WORD):
    """Return the phase words and all slots needing exact fallback."""
    mask = (1 << keep)-1
    shift = keep-word
    bin_size = 1 << shift
    growth = 1+width*(width-1)//2
    results = []
    uncertain = []
    for i in range(width):
        results.append(first >> shift)
        if (first & (bin_size-1))+growth > bin_size:
            uncertain.append(i)
        first = (first+difference) & mask
        difference = (difference+second) & mask
    return results, uncertain


def initial(n, step, phase, bits, keep):
    """Prepare three leading parts for the quadratic 17*n**2 - 31*n + phase."""
    mask = (1 << bits)-1
    p = 17*n*n-31*n+phase
    d = (34*n+17*step-31)*step
    dd = 34*step*step
    return tuple((v & mask) >> (bits-keep) for v in (p, d, dd))


def guard_check():
    checked = misses = flagged = 0
    bits, keep, top, width = 12, 9, 4, 6
    for n, step in ((11, 29), (4037, 35)):
        for phase in range(2**bits):
            state = initial(n, step, phase, bits, keep)
            result, uncertain = leading_words(*state, width, keep, top)
            for j, word in enumerate(result):
                x = n+j*step
                actual = (17*x*x-31*x+phase) % (1 << bits) >> (bits-top)
                if word != actual:
                    assert j in uncertain
                    misses += 1
                checked += 1
            flagged += len(uncertain)
    assert 0 < misses < flagged < checked
    print("guard comparisons, unguarded errors, flags", checked, misses, flagged)


def synthetic():
    bits, keep = 4096, 192
    assert 1+WIDTH*(WIDTH-1)//2 < 2**29
    assert 6400*SLOTS*2**29 < 2**(keep-WORD-62)
    rng = Random(20991)
    n, step, phase = (rng.getrandbits(bits) for _ in range(3))
    start = process_time()
    state = initial(n, step, phase, bits, keep)
    setup = process_time()-start
    start = process_time()
    for _ in range(4):
        result, uncertain = leading_words(*state, WIDTH)
    seconds = (process_time()-start)/4
    assert not uncertain
    indices = [0, 1, WIDTH-2, WIDTH-1]+rng.sample(range(2, WIDTH-2), 512)
    for i in indices:
        x = n+i*step
        exact = (17*x*x-31*x+phase) % (1 << bits) >> (bits-WORD)
        assert result[i] == exact
    # Charge the measured recurrence against the three-primary calendar.
    allowance = 7_199_776.88/(6400*BLOCKS)
    print("synthetic setup s, kernel s/row, checks", setup, seconds, len(indices))
    print("kernel s/grid, 6400 grids, remaining s/setup",
          seconds*BLOCKS, seconds*BLOCKS*6400, allowance-seconds)


if __name__ == "__main__":
    ceilings()
    lifted_words()
    guard_check()
    synthetic()
