"""Search both mirrored halves of Prime Grid for complete runs of 1+T/d."""
from hashlib import sha256
from math import gcd, isqrt, lcm, prod

from flint import ctx, fmpz
import numpy as np

from grid_record_pixels import GRID, LAST, WIDTH, viewer_rows
from grid_strip_holdout import Score, small_primes

SPANS = [5_516_280, 18_164_160, 51_755_760, 175_472_640, 322_030_800]
FIRST_EIGHT = 7_321_991_040


def grid_runs():
    """Each T must be a multiple of 420, even before considering primality."""
    step = lcm(*range(1, 8))
    length = (LAST - 1) // step
    html = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = html[html.index("function at(n,"):html.index("function changeInNumber(")]
    tours = html[html.index("const divisionRuns="):html.index("const scalePatterns=")]
    result = viewer_rows(f"""
    const W={WIDTH}, C=(W-1)/2, both=true, rowCount=W;
    const format=n=>String(n), length={length};
    {mapping}
    {tours}
    const hits=new Uint8Array(length);
    for(let d=1;d<=7;d++){{
      const stride={step}/d;
      const flags=primeProgression(1+length*stride,length,stride);
      for(let k=1;k<=length;k++) hits[k-1]+=flags[length-k];
    }}
    const spans=[];
    for(let i=0;i<length;i++) if(hits[i]===7) spans.push((i+1)*{step});
    if(spans.length!==divisionRuns.length) throw Error("Unexpected number of tours");
    for(const [i,span] of spans.entries()){{
      const tour=divisionRuns[i];
      if(tour.span!==span || tour.primes.length!==7) throw Error("Incorrect tour");
      for(const [j,n] of tour.primes.entries()){{
        if((n-1)*(j+1)!==span) throw Error("Wrong division");
        for(const lower of [false,true]){{
          const {{x,y}}=at(n,lower);
          if(numberAt(Math.floor(x),Math.floor(y))!==n) throw Error("Bad reflection");
        }}
      }}
    }}
    process.stdout.write(hits);
    """)
    hits = np.frombuffer(result, dtype=np.uint8)
    assert hits.size == length
    winners = (step * (np.flatnonzero(hits == 7) + 1)).tolist()
    assert winners == SPANS
    print("Multiples checked, histogram of prime counts", length, np.bincount(hits))
    for span in winners:
        assert span % 8 == 0
        row = [span // d + 1 for d in range(1, 9)]
        assert [bool(fmpz(n).is_prime()) for n in row] == [True]*7 + [False]
        print(span, row[:7], "eighth", row[-1], "least divisor",
              next(p for p in small_primes(251) if row[-1] % p == 0))


def outside_grid():
    """Independent search on every eligible multiple in the next interval."""
    step = 2*lcm(*range(1, 9))
    start = (LAST - 1)//step + 1
    stop = FIRST_EIGHT//step + 1
    keep = np.ones(stop - start, dtype=bool)
    for p in small_primes(251):
        for d in range(1, 9):
            stride = step//d
            if stride % p:
                keep[(-pow(stride, -1, p) - start) % p::p] = False
    candidates = (np.flatnonzero(keep) + start).tolist()
    hits = [step*k for k in candidates
            if all(fmpz(1+k*(step//d)).is_prime() for d in range(1, 9))]
    assert hits == [FIRST_EIGHT]
    assert FIRST_EIGHT % 9 == 0 and (FIRST_EIGHT//9 + 1) % 79 == 0
    print("Additional multiples, screened, first eight", stop - start, len(candidates), hits)
    print("External primes", [FIRST_EIGHT//d + 1 for d in range(1, 9)])


def prediction():
    """Does a run at d=1..4 or 1..7 make the eighth position more likely?"""
    first = 2**26 + 1
    count = 2**25
    chunk = 2**21
    step = 2*lcm(*range(1, 9))
    assert 1 + first*(step//8) > FIRST_EIGHT+1
    primes = list(small_primes(isqrt(1+(first+count-1)*step)))
    assert first > primes[-1]
    strikes = {d: [(p, -pow(step//d, -1, p) % p)
                   for p in primes if (step//d) % p] for d in range(1, 9)}

    def flags(d, start):
        live = bytearray([1])*chunk
        early = None
        for p, residue in strikes[d]:
            pos = (residue-start) % p
            live[pos::p] = bytes(1+(chunk-1-pos)//p)
            if p == 251 and d == 8:
                early = np.frombuffer(live, dtype=bool).copy()
        return np.frombuffer(live, dtype=bool), early

    def totals(values):
        return values.reshape(-1, 4096).sum(axis=1, dtype=np.int64)

    scores = {(k, cut): Score() for k in (4, 7) for cut in (7, 251)}
    for start in range(first, first+count, chunk):
        target, screened = flags(8, start)
        eligible = {7: np.ones(chunk, bool), 251: screened}
        picks = np.ones(chunk, bool)
        for d in range(1, 8):
            picks &= flags(d, start)[0]
            if d not in (4, 7):
                continue
            for cut, live in eligible.items():
                scores[d, cut].add(totals(live), totals(live & picks),
                                   totals(target), totals(target & picks))
            for index in np.flatnonzero(picks).tolist():
                span = step*(start+index)
                assert all(fmpz(1+span//j).is_prime() for j in range(1, d+1))
                assert fmpz(1+span//8).is_prime() == target[index]
    for (k, cut), score in scores.items():
        score.report(f"First {k} prime, target screened through {cut}")
        if cut == 7:
            print("CRT ratio for primes 11 to 251",
                  prod(1-k/((p-1)*(p-k)) for p in primes if 7 < p <= 251))


def replication():
    """Check the rare seven-neighbor case on a further 2^30 fresh spans."""
    step = 1680
    low, high = 2**30, 2**31
    assert 1+step*(low+1)//8 > 1+step*(2**26+2**25)
    period = prod(small_primes(19))//2
    live = np.ones(period, dtype=bool)
    for p in small_primes(19):
        for d in range(1, 8):
            stride = step//d
            if stride % p:
                live[-pow(stride, -1, p) % p::p] = False
    offsets = step*np.flatnonzero(live)
    trial = tuple(p for p in small_primes(251) if p > 19)
    wheel = prod(small_primes(251))
    seven, screened, eight = [], [], []
    for block in range(low//period, high//period+1):
        spans = step*period*block+offsets
        spans = spans[(spans > step*low) & (spans <= step*high)]
        for p in trial:
            spans = spans[spans % p < p-7]
        for span in spans.tolist():
            if all(fmpz(1+span//d).is_prime() for d in range(1, 8)):
                k = span//step
                seven.append(k)
                n = 1+span//8
                if gcd(n, wheel) == 1:
                    screened.append(k)
                    if fmpz(n).is_prime():
                        eight.append(k)
    print("Replication, seven, eighth passes 251, all eight", len(seven), len(screened), len(eight))
    print("First eight-prime k values", eight[:6])
    assert (len(seven), len(screened), len(eight)) == (234, 75, 31)
    starts = [k-((k-1) % 4096) for k in screened]
    assert len(set(starts)) == len(screened)
    reference = Score()
    for start, k in zip(starts, screened, strict=True):
        row = [1+210*j for j in range(start, start+4096)]
        eligible = sum(gcd(n, wheel) == 1 for n in row)
        primes = sum(fmpz(n).is_prime() for n in row)
        reference.add(*(np.array([v]) for v in (eligible, 1, primes, int(k in eight))))
    reference.report("Replication, local blocks after screening")
    for values in (seven, screened, eight):
        print("SHA256 of uint32 LE k values", sha256(np.array(values, dtype="<u4")).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for verification")
    ctx.threads = 1
    grid_runs()
    outside_grid()
    prediction()
    replication()
