"""Find all full divisor patterns with at least ten distinct prime pixels."""
from collections import Counter
from hashlib import sha256
from json import loads
from math import isqrt
from subprocess import run
from tempfile import TemporaryDirectory
from time import monotonic

from flint import ctx, fmpz

from grid_record_pixels import LAST, viewer_rows
from grid_scalar_double import compile_native

RECORD = (16, 30, 104654)
TRIPLES_HASH = "f0005ec514b964eaa029d898b2e39469bd255b3b16ad4709b2ba8c354972bbe2"


def divisors(w):
    low = [i for i in range(1, isqrt(w)+1) if w % i == 0]
    return low + [w//i for i in reversed(low) if w//i != i]


def boxes():
    """Complete a pattern by appending one prime power to its largest divisor."""
    return loads(viewer_rows("""
    const limit=last-1;
    const odd=Buffer.alloc((limit>>4)+1);
    const block=1<<19;
    for(let base=0;base<=limit/2;base+=block){
        const end=Math.min(limit/2,base+block-1);
        const line=primeProgression(1+2*end,end-base+1,2);
        for(let i=base;i<=end;i++){
            if(line[end-i]) odd[i>>3]|=1<<(i&7);
        }
    }
    function prime(n){
        const i=n>>1;
        return (odd[i>>3]>>(i&7))&1;
    }
    // A further single factor could give ten stops only at five or more
    // current divisors. In that case w >= 16 for five, or >= 12 for six.
    const primes=[2];
    for(let p=3;p<=limit/24;p+=2) if(prime(p)) primes.push(p);
    const hits=[];
    const distances=[];
    let probes=0;
    function grow(c,w,count,index){
        const room=Math.floor(limit/(c*w));
        let need=1;
        while(count*2**need<10) need++;
        for(let i=index;i<primes.length;i++){
            const p=primes[i];
            if(p**need>room) break;
            let size=count;
            for(let power=p;power<=room;power*=p){
                let j=0;
                for(;j<count;j++){
                    const distance=distances[j]*power;
                    probes++;
                    if(!prime(1+distance)) break;
                    distances[size+j]=distance;
                }
                if(j!==count) break;
                size+=count;
                if(size>=10) hits.push([size,c,w*power]);
                if(p*power<room) grow(c,w*power,size,i+1);
            }
        }
    }
    // Odd c forces c=1, then w is a power of two and 9 stops the chain.
    for(let c=2;c*48<=limit;c+=2){
        if(!prime(1+c)) continue;
        distances[0]=c;
        grow(c,1,1,0);
    }
    process.stdout.write(JSON.stringify({hits,probes}));
    """))


def check_endpoints(hits):
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_radial_box_check")
        result = run(["rtk", "proxy", exe], text=True, capture_output=True, check=True)
    lines = result.stdout.splitlines()
    independent = []
    for line in lines[:-1]:
        _, count, _, c, _, w, _, top = line.split()
        assert int(top) == 1+int(c)*int(w)
        independent.append((int(count), int(c), int(w)))
    assert sorted(independent) == hits
    print("Independent", lines[-1])


def replay():
    start = monotonic()
    data = boxes()
    hits = sorted(tuple(row) for row in data["hits"])
    assert len(set(hits)) == len(hits)
    for count, c, w in hits:
        ds = divisors(w)
        assert count == len(ds) and count >= 10 and 1+c*w <= LAST
        assert all(fmpz(1+c*d).is_prime() for d in ds)
    print("Seconds, extra pixel probes, sizes", monotonic()-start, data["probes"],
          Counter(row[0] for row in hits))
    assert Counter(row[0] for row in hits) == {10: 6, 12: 30, 16: 1}
    triples = sorted((c, w, count) for count, c, w in hits)
    stream = "".join(f"{c} {w} {count}\n" for c, w, count in triples)
    assert sha256(stream.encode()).hexdigest() == TRIPLES_HASH
    assert hits[-1] == RECORD
    count, c, w = RECORD
    print(count, c, w, [1+c*d for d in divisors(w)])
    check_endpoints(hits)
    return hits


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    replay()
