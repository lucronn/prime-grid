"""Test diagonal overlaps on a second window and apply the visible factors to the ternary family."""
from hashlib import sha256
from pathlib import Path
import sys
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_companion_powers import viewer_sieve
from grid_record_ternary_center import (CARRY, COUNT, E, FIRST, LAST, R, RATIO_BITS,
                                        RATIO_FLOOR, WINDOW_TRITS, Division, odd_lift, sieve_data)
from grid_record_ternary_scan import LIMIT, layers
from grid_strip_holdout import small_primes
from grid_translate_family import screen
from mersenne_grid_selection import GRID, LAST as EDGE, WIDTH
from principal_factorial_screen import remainder_tree

STEP = WIDTH+1
BREAK = 1 << 21
END = (1 << 22)-1
PACKED = Path(__file__).with_suffix(".bits")
WINDOW = 3**WINDOW_TRITS
DIGEST = "4b26031429d472e08de2bf4a22033c1eeabe48686659d67693afca8e52f0f967"


def diagonals():
    """Use the visualizer's diagonal sieve and verify each position in both halves."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    data = viewer_sieve(EDGE, f"""
        const W={WIDTH}, C=(W-1)/2, both=true;
        const floor={LIMIT+1}, end={END}, step=W+1;
        {mapping}
        const result=Buffer.alloc(end+1);
        for(let high=end; high>end-step; high--){{
            if(![1,7].includes(high%8)) continue;
            const count=1+Math.floor((high-floor)/step);
            const line=primeProgression(high,count,step);
            for(let i=0; i<count; i++){{
                const n=high-i*step;
                const y=Math.floor((last-n)/W), x=(last-n)%W;
                if(numberAt(x,y)!==n || numberAt(2*C-x,2*C-y)!==n) throw Error("mapping");
                result[n]=line[i];
            }}
        }}
        process.stdout.write(result);
    """)
    assert STEP == 32768 and len(data) == END+1
    primes = np.flatnonzero(np.frombuffer(data, np.uint8))
    reference = [p for p in small_primes(END) if p > LIMIT and p % 8 in (1, 7)]
    assert np.array_equal(primes, reference)
    assert sha256(data).hexdigest() == "55fb049eaf457307805b3c9983be120226c3da8b32e68c5884e228191449e0c3"
    print("Eligible prime pixels", len(primes), "SHA-256", sha256(data).hexdigest())
    return primes


def matches(primes, low, high):
    """Both pixels within the window, with no wrapping over a screen edge."""
    scores = {}
    for k in range(1, 17):
        a = primes[(primes >= low) & (primes < high-k*STEP)]
        a = a[(EDGE-a) % WIDTH >= k]
        b = a+k*STEP
        positions = np.searchsorted(primes, b)
        good = (positions < len(primes)) & (primes[positions.clip(max=len(primes)-1)] == b)
        scores[k] = (len(a), a[good])
    print("Window", low, high-1, "trials / matches", [(n, len(p)) for n, p in scores.values()])
    return scores


def peak(scores):
    return max(scores, key=lambda k: len(scores[k][1]))


def compare(primes, gap):
    """Control all offsets on exactly the same starting pixels."""
    a = primes[(primes >= BREAK) & (primes <= END-16*STEP)]
    a = a[(EDGE-a) % WIDTH >= 16]
    rates = []
    possible = []
    for k in range(1, 17):
        b = a+k*STEP
        count = np.isin(b, primes).sum()
        rates.append(int(count))
        possible.append(int(np.count_nonzero((b % 3 != 0) & (b % 5 != 0))))
    print("Identical starts", len(a), "matches", rates)
    print("After excluding multiples of 3 and 5", possible)
    assert len(a) == 52889 and max(rates) == rates[gap-1] == 12369
    assert rates[0] == 4697 and possible[0] == 19828 and possible[gap-1] == len(a)
    return rates


def repeated(primes, gap):
    """Count starts of each run length, including shorter runs inside longer ones."""
    starts = primes[primes >= BREAK]
    sizes = []
    for length in range(2, 6):
        jump = (length-1)*gap
        starts = starts[((EDGE-starts) % WIDTH >= jump) & np.isin(starts+jump*STEP, primes)]
        sizes.append(len(starts))
    assert BREAK+5*gap*STEP > END and sizes == [12629, 1906, 203, 8]
    print("Runs of 2 through 5 pixels", sizes, "five-pixel starts", starts.tolist())
    return starts


def product(primes):
    stack = [fmpz(int(p)) for p in primes]
    while len(stack) > 1:
        if len(stack) % 2:
            stack.append(fmpz(1))
        stack = [a*b for a, b in zip(stack[::2], stack[1::2], strict=True)]
    return stack[0]


def extended_lift(modulus):
    """Recover the missing high trits of (N_0-1)/Q while extending trial coverage."""
    value, larger = odd_lift(E, R+WINDOW_TRITS)
    q = larger//WINDOW
    k, x = Division(q).divide(value)
    if x % 2 == 0:
        x += q
        k -= 1
    assert k % 2 == 0
    assert Division(q).divide(x << RATIO_BITS)[0] == RATIO_FLOOR
    old, known = sieve_data()
    assert x % fmpz(known) == old
    carry = int(2*k*x % WINDOW)
    packed = int(x % modulus).to_bytes((modulus.bit_length()+7)//8, "little")
    print("Carry, x mod window, packed bytes, digest", carry, old % WINDOW,
          len(packed), sha256(packed).hexdigest())
    return carry, packed


def base_mask():
    """Build one contiguous mask in index order, retaining just primality eligibility."""
    x, precision = sieve_data()
    events = layers(x, precision, small_primes(LIMIT))
    pairs = [(p, (root-FIRST) % p, p, None)
             for p, power, roots in events if p == power for root in roots]
    flags = screen(0, COUNT, pairs)
    assert [flags[(j-FIRST) % 3::3].count(0) for j in range(3)] == [11624939, 11622434, 11622369]
    return flags


def offsets(primes, packed):
    """Two progressions per eligible prime, checked against the original polynomial."""
    residues = remainder_tree(primes, fmpz(int.from_bytes(packed, "little")))
    out = {}
    for pixel, value in zip(primes, residues, strict=True):
        p, x = int(pixel), int(value)
        square = int(fmpz(2).sqrtmod(p))
        delta = square*pow(2, E//2, p) % p
        inverse = pow(2*pow(3, R, p), -1, p)
        left = ((delta-x)*inverse-FIRST) % p
        right = ((-delta-x)*inverse-FIRST) % p
        assert left != right
        # All other hits at step p have the same residue, and a quadratic
        # with nonzero leading coefficient mod p has at most two roots.
        scale = pow(2, E, p)
        stride = pow(3, R % (p-1), p)
        for start in (left, right):
            assert (scale-(x+2*(FIRST+start)*stride)**2) % p == 0
        out[p] = left, right
    return out


def apply(flags, strikes, primes):
    for pixel in primes:
        p = int(pixel)
        for start in strikes[p]:
            flags[start::p] = bytes([2])*(1+(COUNT-1-start)//p)
    return flags.count(0)


def run(gap, matches, strikes):
    flags = base_mask()
    print("Before diagonals", flags.count(0))
    paired = np.union1d(matches, matches+gap*STEP)
    chain = repeated(np.array(list(strikes)), gap)
    five = [int(chain[0])+i*gap*STEP for i in reversed(range(5))]
    for p in five:
        hits = sorted(FIRST+i for offset in strikes[p] for i in range(offset, COUNT, p)
                      if not flags[i])
        y, x = divmod(EDGE-p, WIDTH)
        print("Pixel, prime, number rejected, example j", (x, y), p, len(hits), hits[0])
    after_pairs = apply(flags, strikes, paired)
    assert (len(paired), after_pairs) == (23352, 34337752)
    print("Unique paired pixels", len(paired), "after pairs", after_pairs)
    after_all = apply(flags, strikes, strikes.keys() - set(paired))
    print("After all", after_all, "by j % 3", [flags[(j-FIRST) % 3::3].count(0) for j in range(3)])
    print("SHA-256 of trial statuses", sha256(flags).hexdigest())
    assert len(flags) == COUNT and FIRST+len(flags)-1 == LAST
    assert after_all == 25_378_687
    assert sha256(flags).hexdigest() == "a37a2dac0ebca9d7422da6cf049afd2f03699629831c9d76056c2a6509e6daa6"
    return flags


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    primes = diagonals()
    training = matches(primes, LIMIT+1, BREAK)
    gap = peak(training)
    test = matches(primes, BREAK, END+1)
    print("Best spacings", gap, peak(test))
    assert gap == peak(test) == 15 and len(training[gap][1]) == 14_391
    compare(primes, gap)
    modulus = product(primes)
    if "--lift" in sys.argv:
        carry, packed = extended_lift(modulus)
        assert carry == CARRY
        assert PACKED.read_bytes() == packed
    packed = PACKED.read_bytes()
    assert sha256(packed).hexdigest() == DIGEST
    assert int.from_bytes(packed, "little") < modulus
    run(gap, test[gap][1], offsets(primes, packed))
    print("CPU seconds", round(process_time()-start, 3))
