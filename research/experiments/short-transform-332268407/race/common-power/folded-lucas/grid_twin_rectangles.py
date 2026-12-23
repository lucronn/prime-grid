"""Find matched 4 by 4 prime rectangles using the installed Prime Grid sieve."""
from collections import Counter
from json import loads
from math import isqrt
from time import perf_counter

from flint import ctx, fmpz
import numpy as np

from grid_record_pixels import GRID, LAST, WIDTH, viewer_rows
from grid_straight_runs import pixel
from grid_strip_holdout import small_primes

HEIGHT = WIDTH//2
BASE = 2310
ACROSS = 4620
DOWN = 2886
FIRST = 293_179_543
SECOND = 308_044_073
SHIFT = SECOND-FIRST
A, B = (np.array([[start-ACROSS*i-DOWN*WIDTH*j for i in range(4)] for j in range(4)])
        for start in (FIRST, SECOND))
RADIUS = 6
TILE = 2*RADIUS+1


def scan():
    """Find all horizontal quartets then join rows at equal vertical steps."""
    raw = viewer_rows(f"""
    const W={WIDTH}, ny={HEIGHT}, base={BASE};
    const widths=Array.from({{length:Math.floor((W-1)/(3*base))}},(_,k)=>(k+1)*base);
    """ + """
    const seen=widths.map(b=>Array.from({length:W-3*b},()=>[]));
    for(let y=0;y<ny;y+=64){
      const rows=Math.min(ny-y,64);
      const flags=primeProgression(last-y*W,rows*W,1);
      for(let j=0;j<rows;++j){
        for(let x=0;x<W-3*base;++x){
          const v=j*W+x;
          if(!flags[v]) continue;
          for(let k=0;k<widths.length;k++){
            const b=widths[k];
            if(x>=W-3*b) break;
            if(flags[v+b] && flags[v+2*b] && flags[v+3*b]) seen[k][x].push(y+j);
          }
        }
      }
    }
    const report=[];
    for(const [k,cols] of seen.entries()){
      const matches=[];
      let count=0;
      for(const [x,rows] of cols.entries()){
        count+=rows.length;
        for(const [i,y] of rows.entries()){
          for(let l=i+1;l<rows.length;l++){
            const h=rows[l]-y;
            if(y+3*h>=ny) break;
            if(rows.includes(y+2*h) && rows.includes(y+3*h)){
              matches.push([x,y,h,last-x-W*y]);
            }
          }
        }
      }
      report.push([widths[k],count,matches]);
    }
    process.stdout.write(JSON.stringify(report));
    """)
    report = loads(raw)
    pairs = Counter()
    totals = []
    for width, count, matches in report:
        totals.append((width, count, len(matches)))
        print("Horizontal step, quartets, rectangles", width, count, matches)
        for x, y, h, top in matches:
            pairs[width, h] += 1
            for i in range(4):
                for j in range(4):
                    n = top-width*i-WIDTH*h*j
                    assert pixel(n) == (x+i*width, y+j*h) and fmpz(n).is_prime()
    assert totals == [(2310, 313021, 1), (4620, 228824, 4),
                      (6930, 145342, 2), (9240, 60957, 0)]
    assert pairs.most_common(1) == [((ACROSS, DOWN), 2)] and len(pairs) == 6
    assert [top for w, _, hits in report for _, _, h, top in hits
            if (w, h) == (ACROSS, DOWN)] == [FIRST, SECOND]


def windows():
    """Read both halves, using one flag per distinct numeric label."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function at(n,"):source.index("function changeInNumber(")]
    values = np.stack((A, B)).ravel()
    assert np.all(B-A == SHIFT) and SHIFT == 454*WIDTH-11688
    raw = viewer_rows(f"""
    const W={WIDTH}, C=(W-1)/2, both=true, rowCount=W, downward=false, r={RADIUS};
    {mapping}
    const values={values.tolist()};
    """ + """
    for(const n of values){
      const pos=at(n,false), x=Math.floor(pos.x), y=Math.floor(pos.y);
      for(let j=-r;j<=r;j++){
        for(let i=-r;i<=r;i++){
          const label=n-i-W*j;
          if(numberAt(x+i,y+j)!==label || numberAt(W-1-x-i,W-1-y-j)!==label)
            throw Error("Grid coordinates disagree");
        }
        process.stdout.write(primeProgression(n+r-W*j,2*r+1,1));
      }
    }
    """)
    flags = np.frombuffer(raw, np.uint8).reshape(2, 4, 4, TILE, TILE).astype(bool)
    offsets = np.arange(-RADIUS, RADIUS+1)
    labels = values[:, None, None] - WIDTH*offsets[None, :, None] - offsets
    assert len(np.unique(labels)) == flags.size
    for n, flag in zip(labels.flat, flags.flat, strict=True):
        assert bool(fmpz(int(n)).is_prime()) == flag
    hits = flags.all(axis=0).sum(axis=(0, 1))
    assert hits[RADIUS, RADIUS] == 16 and (hits == 16).sum() == 1
    hits[RADIUS, RADIUS] = 0
    print("Distinct labels, other pairs, best other score, offsets (dy, dx)",
          flags.size, hits.sum(), hits.max(), (np.argwhere(hits == hits.max())-RADIUS).tolist())
    return flags


def fresh(start=600_000_000):
    """Translate all 32 positions together. Every source and target is distinct."""
    print("Translation", start)
    blocks = 800
    span = 4*ACROSS*blocks
    assert span < SHIFT and span+SHIFT < DOWN*WIDTH
    assert start + A.min() > LAST
    primes = tuple(small_primes(isqrt(start+SECOND+span)))
    # The four intervals in a row tile each run of 4*ACROSS without overlap.
    def row(origin):
        low = int(origin[-1])+start
        sieve = np.ones(span, bool)
        for p in primes:
            if p > 251:
                break
            sieve[-low % p::p] = False
        eligible = sieve.copy()
        for p in primes:
            if p > 251:
                sieve[-low % p::p] = False
        return [mask.reshape(blocks, 4, ACROSS)[:, ::-1, :] for mask in (eligible, sieve)]

    totals = np.zeros((3, 4), dtype=np.int64)
    expected = np.zeros(3)
    context = np.zeros((blocks, ACROSS), np.uint8)
    for j, (left, right) in enumerate(zip(A, B, strict=True)):
        source_ok, source = row(left)
        target_ok, target = row(right)
        assert (source <= source_ok).all() and (target <= target_ok).all()
        if j < 3:
            context += (source & target).sum(axis=1, dtype=np.uint8)
        else:
            # Reveal the first three rows. Test whether two or more hits there
            # help predict the final row where the first rectangle is prime.
            pool = source & target_ok
            picks = pool & (context[:, None, :] >= 2)
            n, s, t, hits = (mask.sum(axis=2) for mask in
                             (pool, picks, pool & target, picks & target))
            assert n.min() > 1
            reference = s*t/n
            sd = np.sqrt((reference*(1-s/n)*(n-t)/(n-1)).sum())
            print("Matched pairs in the first three rows", np.bincount(context.ravel()).tolist())
            print("Last row eligible, picked, target primes, hits, expectation, sd, z",
                  n.sum(), s.sum(), t.sum(), hits.sum(), reference.sum(), sd,
                  (hits.sum()-reference.sum())/sd)
        for index, pool in enumerate((np.ones_like(target), target_ok, target_ok & source_ok)):
            counts = np.array([mask.sum(axis=2) for mask in
                               (pool, pool & target, pool & source, pool & target & source)])
            totals[index] += counts.sum(axis=(1, 2))
            expected[index] += (counts[1]*counts[2]/np.maximum(counts[0], 1)).sum()
        for i in range(4):
            for block in range(0, blocks, 7):
                t = (block*409 + 41*i) % ACROSS
                for values, data in ((left, source), (right, target)):
                    n = int(values[i])+start+4*ACROSS*block+t
                    assert bool(fmpz(n).is_prime()) == data[block, i, t]
    assert totals[0, 0] == 16*blocks*ACROSS
    for name, counts, reference in zip(("all", "target screened", "both screened"),
                                        totals, expected, strict=True):
        print(name, "eligible, target primes, picks, matches, matched expectation, ratio",
              counts.tolist(), reference, counts[3]/reference)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = perf_counter()
    scan()
    print("Viewer scan wall seconds", perf_counter()-started)
    windows()
    fresh()
    fresh(1_200_000_000)
    fresh(1_800_000_000)
    fresh(2_400_000_000)
