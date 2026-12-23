"""Count how many distinct prime pixels have distances dividing the same span."""
from functools import lru_cache
from json import loads
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
import numpy as np

from grid_radial_box import divisors
from grid_record_pixels import GRID, LAST, WIDTH, viewer_rows
from grid_strip_holdout import small_primes

HALF = (LAST-1)//2
SEED = 367_567_200
PRIMES = list(small_primes(3000))


@lru_cache(None)
def least(shape, start):
    """Smallest product of distinct prime powers with these descending exponents."""
    return prod(PRIMES[start+i]**e for i, e in enumerate(shape))


def shapes(threshold, shape=(), tau=1):
    if tau >= threshold:
        yield shape
    maximum = shape[-1] if shape else HALF.bit_length()
    for e in range(1, maximum+1):
        extended = (*shape, e)
        if least(extended, 0) > HALF:
            break
        yield from shapes(threshold, extended, tau*(1+e))


def products(shape, limit=HALF, start=0):
    """Assign all distinct permutations to strictly increasing primes."""
    if not shape:
        yield 1
        return
    for j, exponent in enumerate(shape):
        if j and exponent == shape[j-1]:
            continue
        remaining = shape[:j]+shape[j+1:]
        for i in range(start, len(PRIMES)-len(remaining)):
            power = PRIMES[i]**exponent
            if power*least(remaining, i+1) > limit:
                break
            for tail in products(remaining, limit//power, i+1):
                yield power*tail


def candidates():
    baseline = sum(fmpz(1+d).is_prime() for d in divisors(SEED))
    # All odd prime labels have an even predecessor. The label 2 adds one.
    options = list(shapes(baseline-1))
    bound = max(HALF//least(shape[:-1], 0) for shape in options)
    assert bound < PRIMES[-1]
    rows = sorted(n for shape in options for n in products(shape))
    assert len(rows) == len(set(rows)) and SEED//2 in rows
    print("Baseline, shapes, largest prime bound, tested half-spans", baseline,
          len(options), bound, len(rows))
    return np.array(rows, dtype="<u4")


def count_pixels(rows):
    """Generate the odd-pixel flags from the HTML and read all surviving spans."""
    with TemporaryDirectory() as folder:
        path = Path(folder)/"span.u32le"
        rows.tofile(path)
        scan = f"const bytes=require('fs').readFileSync({str(path)!r});\n"
        data = viewer_rows(scan+r"""
        const spans=new Uint32Array(bytes.buffer,bytes.byteOffset,bytes.byteLength/4);
        const odds=Buffer.alloc((last>>4)+1);
        for(let start=1;start<=last>>1;start+=1<<19){
            const end=Math.min(last>>1,start+(1<<19)-1);
            const line=primeProgression(1+2*end,end-start+1,2);
            for(let t=start;t<=end;t++) if(line[end-t]) odds[t>>3]|=1<<(t&7);
        }
        const scores=new Uint16Array(spans.length);
        const ds=[1];
        for(let i=0;i<spans.length;i++){
            ds.length=1;
            let n=spans[i];
            for(const p of small){
                if(p*p>n) break;
                if(n%p) continue;
                const size=ds.length;
                let power=1;
                do{
                    power*=p;
                    n/=p;
                    for(let k=0;k<size;k++) ds.push(ds[k]*power);
                }while(n%p===0);
            }
            if(n>1){
                const size=ds.length;
                for(let k=0;k<size;k++) ds.push(ds[k]*n);
            }
            let count=1;
            for(const d of ds) count+=(odds[d>>3]>>(d&7))&1;
            scores[i]=count;
        }
        process.stdout.write(new Uint8Array(scores.buffer));
        """)
    scores = np.frombuffer(data, "<u2")
    assert len(scores) == len(rows)
    return scores


def visible(span):
    """Use both directions, including p=2 once."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function at(n"):source.index("function changeInNumber(")]
    values = [1+d for d in divisors(span)]
    data = viewer_rows(f"""
    const W={WIDTH}, C=(W-1)/2, rowCount=W, both=true, downward=false;
    {mapping}
    const labels=[];
    for(const n of {values}) {{
        for(const lower of [false,true]) {{
            const point=at(n,lower);
            if(numberAt(Math.floor(point.x),Math.floor(point.y))!==n) throw Error("Mapping");
        }}
        if(primeProgression(n,1,1)[0]) labels.push(n);
    }}
    process.stdout.write(JSON.stringify(labels));
    """)
    labels = loads(data)
    assert labels == [n for n in values if fmpz(n).is_prime()]
    print("Span, factorization, divisors, prime pixels", span, fmpz(span).factor(),
          len(values), len(labels))
    print("Largest labels and complements", [(n, span//(n-1)) for n in labels[-12:]])
    return labels


def pairs(span, labels):
    occupied = set(labels)
    return [(n, 1+span//(n-1)) for n in labels
            if (n-1)**2 < span and 1+span//(n-1) in occupied]


def main():
    rows = candidates()
    scores = count_pixels(rows)
    top = int(scores.max())
    winners = [2*int(n) for n in rows[scores == top]]
    print("Best count and all spans attaining it", top, winners)
    assert len(rows) == 72_666 and top == 351 and winners == [SEED]
    labels = visible(SEED)
    matched = pairs(SEED, labels)
    assert len(labels) == top and len(matched) == 47
    print("Matched pairs", len(matched), matched[:4], matched[-4:])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    main()
