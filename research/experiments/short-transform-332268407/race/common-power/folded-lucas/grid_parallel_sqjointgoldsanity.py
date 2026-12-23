"""Independent audit of the paired Prime Grid selector and screened prefix."""
from hashlib import sha256
from math import ceil, exp, expm1, isqrt, log, log1p, sqrt
from subprocess import check_output

import numpy as np

from grid_parallel_sanity import benchmark
from grid_parallel_sqjointgold import VIEWER
from grid_parallel_sqjointgoldstep import projective_rows
from mersenne_grid_selection import LAST


def primes_through(bound):
    valid = bytearray(b"\1")*(bound+1)
    valid[:2] = b"\0\0"
    for p in range(2, isqrt(bound)+1):
        if valid[p]:
            valid[p*p::p] = bytes(1+(bound-p*p)//p)
    return np.flatnonzero(np.frombuffer(valid, dtype=np.uint8)).tolist()


def viewer_counts(depths):
    """Use the installed viewer on the upper interval of each pair of lines."""
    html = VIEWER.read_text()

    def extract(start, stop):
        first = html.index(start)
        return html[first:html.index(stop, first)]

    source = "\n".join([
        "'use strict';",
        extract("const originalWidth=", "const options=new URLSearchParams"),
        extract("const small = [];", "function at("),
        extract("const inverseByStride=", "function primeLine("),
        f"const depths={list(depths)};",
        """
        for (const depth of depths) {
            const size=2**depth;
            // Keep complete residue blocks at the outer edge of the viewer.
            const stop=Math.min(size, 8*Math.floor(last/64));
            if (stop<=size/2) throw Error("outside viewer");
            const totals=new Array(8).fill(0);
            for (const residue of [3,5]) {
                for (let end=stop; end>size/2;) {
                    const count=Math.min(end-size/2, 2**19);
                    const line=primeProgression(8*(end-1)+residue, count, 8);
                    for (let i=0; i<count; ++i) {
                        const pos=residue===3 ? end-1-i : size-end+i;
                        totals[pos&7]+=line[i];
                    }
                    end-=count;
                }
            }
            console.log(depth,...totals);
        }
        """,
    ])
    result = check_output(["rtk", "proxy", "node", "-"], input=source, text=True)
    return {int(row[0]): list(map(int, row[1:])) for row in map(str.split, result.splitlines())}


def odd_sieve_counts(j, primes):
    """Independently sieve contiguous odd integers, then bin by value mod 64."""
    bound = 1 << (j+3)
    stop = min(bound, LAST//64*64)
    totals = np.zeros(32, dtype=np.int64)
    for low in range(bound//2, stop, 1 << 21):
        high = min(low+(1 << 21), stop)
        flags = np.ones((high-low)//2, dtype=np.uint8)
        for p in primes[1:]:
            if p*p >= high:
                break
            first = max(p*p, (low//p+1)*p)
            if first%2 == 0:
                first += p
            flags[(first-low-1)//2::p] = 0
        totals += flags.reshape(-1, 32).sum(axis=0, dtype=np.int64)
    # n = 8t+3 or m = -8t-3 mod 64.
    return (totals[1::4] + totals[2::4][::-1]).tolist()


def check_viewer():
    depths = range(16, 27)
    table = list(projective_rows(16, 15))
    masks = {j: table[8+j%8] & 255 for j in depths}
    assert [masks[j] for j in (23, 24, 25)] == [255, 0x89, 0xac]
    assert masks[26] == 0xbe
    # Depth 23 selects every entry and provides no contrast.
    counts = viewer_counts(depths)
    primes = primes_through(isqrt(LAST))
    summaries = []
    for j in depths:
        row = counts[j]
        assert row == odd_sieve_counts(j, primes)
        total = sum(row)
        hits = sum(row[r] for r in range(8) if (masks[j] >> r) & 1)
        size = (min(1 << (j+3), LAST//64*64)-(1 << (j+2)))//4
        assert size > 0 and size % 8 == 0
        chosen = (size//8)*masks[j].bit_count()
        expected = total*chosen/size
        variance = expected*(1-total/size)*(size-chosen)/(size-1)
        print(j, hex(masks[j]), hits, chosen, total, size, expected)
        summaries.append((hits, chosen, total, size, expected, variance))
    for name, rows in (("replay", summaries[:7]), ("fresh", summaries[8:10]),
                       ("outer edge", summaries[10:]), ("depths 24–26", summaries[8:])):
        hits, chosen, total, size, expected, variance = map(sum, zip(*rows))
        if name == "replay":
            assert (hits, chosen, expected) == (484159, 3956736, 484599.25)
        print(name, "selected", hits, chosen, "all", total, size,
              "rate vs expected", hits/chosen, expected/chosen,
              "expected", expected, "ratio", hits/expected,
              "reference z", (hits-expected)/sqrt(variance))


def check_target():
    # Use the direct affine formula, inverting its slope separately modulo each p.
    a, b = 105_852_409, 167_772_092
    width = 1 << 22
    flags = bytearray(b"\1")*width
    log_product = 0.0
    for p in primes_through(width-1):
        log_product -= log1p(-1/p)
        if p < 5:
            continue
        base = pow(3, a, p)
        intercept = 1 + 4*base*(3*pow(2, b, p) + 1)
        step = 8*base
        start = -intercept*pow(step, -1, p) % p
        assert (intercept+step*start) % p == 0
        flags[start::p] = bytes(1+(width-1-start)//p)
    digest = sha256(flags).hexdigest()
    survivors = flags.count(1)
    print("removed", width-survivors, "survivors", survivors, digest)
    assert digest == "4d2d57a8b5900fa56cb2a9f070230612c16985d7b604b187faa6781590411431"
    assert survivors == 463436
    # Upper and lower log bounds from 12*P*2^b < m < 13*P*2^b.
    for multiplier in (12, 13):
        log_m = log(multiplier)+a*log(3)+b*log(2)
        assert 101008867 < log_m/log(10) < 101008868
        odds = log_m/exp(log_product)
        tests = ceil(log(.5)/log1p(-1/odds))
        print("conditional odds 1 in", odds, "batch P", -expm1(survivors*log1p(-1/odds)),
              "50% trials", tests, "one-year seconds", 365*86400/tests)
        print("unscreened model P", -expm1(width*log1p(-3/log_m)))
    benchmark()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_viewer()
    check_target()
