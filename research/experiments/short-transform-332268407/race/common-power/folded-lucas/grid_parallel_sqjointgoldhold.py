"""Test the lifted groups on unseen larger entries and a certifiable progression."""
from math import gcd
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_parallel_sqjointgold import viewer_lines
from grid_parallel_sqjointgoldstep import ODD_BLOCK_128, projective_rows
from grid_strip_holdout import small_primes

DEPTH = 335_544_192
EXPONENT = DEPTH+3
POWER = 105_852_409
OFFSET = 167_772_092
ROWS = 167_772_089
CUTOFF = 1_000_000


def viewer_control():
    # Freeze all selectors at N <= 2^18 before consulting larger entries.
    seeds = list(projective_rows(16, 15))
    patterns = [seeds[8+j%8] & 255 for j in range(16, 23)]
    p, q = viewer_lines(22)
    observed = expected8 = selected = 0
    for j, pattern in enumerate(patterns, 16):
        size = 1 << j
        half = size//2
        # The larger member is N-n for t < half, and n for t >= half.
        # The tested larger numbers at distinct depths occupy disjoint intervals.
        flags = np.concatenate((q[half:size][::-1], p[half:size]))
        sums = flags.reshape(-1, 8).sum(axis=0)
        keep = np.array([(pattern >> i) & 1 for i in range(8)], bool)
        hits = int(sums[keep].sum())
        total = int(sums.sum())
        rows = size//8*pattern.bit_count()
        observed += hits
        expected8 += total*pattern.bit_count()
        selected += rows
        print("Depth, mask, selected primes, selected, primes, size",
              j, hex(pattern), hits, rows, total, size)
    print("Larger entries, selected, actual primes, depth-matched expectation",
          (1 << 23)-(1 << 16), selected, observed, expected8/8)
    assert (selected, observed, expected8) == (3_956_736, 484_159, 3_876_794)


def size_checks():
    log2_3 = arb(3).log()/arb(2).log()
    assert POWER*log2_3 > arb(EXPONENT)/2
    # 3*2^OFFSET < u < (13/4)*2^OFFSET on the entire interval.
    assert ROWS+3 == OFFSET
    assert 2+POWER*log2_3+OFFSET+log2_3 > EXPONENT-1
    # 1+4Pu < 13 P 2^OFFSET, using the slack of at least one in u.
    assert arb(13).log()/arb(2).log()+POWER*log2_3+OFFSET < EXPONENT-2+log2_3
    rate = arb(2).log()/arb(10).log()
    assert rate*(EXPONENT-1) > 101_008_867 and rate*EXPONENT < 101_008_868
    assert ROWS-29 == 167_772_060
    print("log2 P", POWER*log2_3)


def local_bound():
    # Each bound is a sum of two positive terms. Allow an extra bit for addition.
    log2 = arb(2).log()
    for b, d, target in [(1024, 131072, 1155300), (65536, 2048, 4309),
                         (131072, 1024, 1035)]:
        mass = 2*arb(1).exp()*(1+b*log2).log()
        tail = 4+d*(3*arb(1).exp()*mass/d).log()/log2
        rounding = 4+d*(b+1+arb(3).log()/log2)-(ROWS-29)
        assert tail < -target-1 and rounding < -target-1
        print("Factor bits, truncation, log2 tail and rounding, cap",
              b, d, float(tail), float(rounding), -target)


def reduced_witnesses():
    tests = primes = 0
    for a in range(3, 9):
        power = 3**a
        for u in range(1, power//4, 2):
            m = 1+4*u*power
            assert power**2 > m
            good = False
            for base in range(2, 65):
                x = pow(base, (m-1)//3, m)
                if pow(x, 3, m) != 1:
                    break
                if gcd(x-1, m) == 1:
                    good = True
                    break
            assert good == bool(fmpz(m).is_prime())
            tests += 1
            primes += good
    print("Reduced certificate decisions and primes", tests, primes)


def screen():
    length = 1 << 22
    odd = ODD_BLOCK_128
    low = pow(3, POWER, 256)
    addresses = [(-(1+low*(1+2*i))//2) % 128 for i in range(128)]
    assert len(set(addresses)) == 128
    pattern = np.array([(odd >> r) & 1 for r in addresses], dtype=bool)
    assert pattern.sum() == 63
    alive = np.ones(length, dtype=np.uint8)
    joint = np.ones(length, dtype=np.uint8)
    for p in small_primes(CUTOFF):
        if p <= 3:
            continue
        power = pow(3, POWER, p)
        first = 1+4*power*(3*pow(2, OFFSET, p)+1)
        inv = pow(8*power, -1, p)
        m_root = (-first*inv) % p
        n_root = ((pow(2, EXPONENT, p)-first)*inv) % p
        assert m_root != n_root
        # Independently evaluate both labels at their roots using FLINT.
        factor = pow(fmpz(3), POWER, p)
        offset = 3*pow(fmpz(2), OFFSET, p)+1
        assert (1+4*factor*(offset+2*m_root)) % p == 0
        assert (pow(fmpz(2), EXPONENT, p)-1-4*factor*(offset+2*n_root)) % p == 0
        alive[m_root::p] = 0
        joint[n_root::p] = 0
    joint &= alive
    assert (int(alive.sum()), int(joint.sum())) == (511_751, 54_886)
    for label, row in (("m", alive), ("both", joint)):
        by_class = row.reshape(-1, 128).sum(axis=0)
        print(label, "retained in odd groups, all survivors, uniform expectation",
              int(by_class[pattern].sum()), int(row.sum()), int(row.sum())*63/128)
    print("Odd-group positions, all positions", length*63//128, length)
    # The odd group t & (j+127) = 5 includes n = 43 and a composite complement.
    assert (odd >> 5) & 1 and fmpz(43).is_prime()
    for p in (7, 11, 631):
        assert fmpz(p).is_prime()
        assert (pow(2, EXPONENT, p*p)-43) % (p*p) in range(p, p*p, p)
    return alive, joint


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    viewer_control()
    size_checks()
    local_bound()
    reduced_witnesses()
    screen()
    print("Python CPU seconds", round(process_time()-start, 3))
