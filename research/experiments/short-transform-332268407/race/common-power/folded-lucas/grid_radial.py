"""Search the Prime Grid for integer dilations of both pixel coordinates."""
from collections import Counter
from json import loads
from math import gcd, isqrt

from flint import ctx, fmpz
import numpy as np

from grid_record_pixels import GRID, LAST, WIDTH, viewer_rows
from grid_strip_holdout import PRIMES

C = WIDTH//2
LENGTH = 5


def runs():
    """One representative per pair of reflected rays, including the middle row."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    for scale in range(2, isqrt(isqrt(C))+1):
        side = C//scale**(LENGTH-1)
        raw = viewer_rows(f"""
            const both=true,W={WIDTH},C={C},s={side};
            {mapping}
            for (let y=0;y<=s;y++) {{
                const left=y ? -s : 1;
                for (let j=0;j<{LENGTH};j++) {{
                    const a={scale}**j;
                    const flags=primeProgression(1+a*(W*y+s),s-left+1,a);
                    for (let x=left;x<=s;x++) {{
                        const n=1+a*(W*y+x);
                        if(numberAt(C-a*x,C-a*y)!==n || numberAt(C+a*x,C+a*y)!==n)
                            throw Error("Reflected label mismatch");
                    }}
                    process.stdout.write(flags.reverse());
                }}
            }}
        """)
        flags = np.frombuffer(raw, np.uint8)
        center = flags[:LENGTH*side].reshape(LENGTH, side).T
        upper = flags[LENGTH*side:].reshape(side, LENGTH, 2*side+1).transpose(0, 2, 1)
        viewed = np.vstack((center, upper.reshape(-1, LENGTH)))
        assert len(viewed) == 2*side*(side+1)
        # The starting distance is linear in the signed column offset.
        index = 0
        for y in range(side+1):
            for x in range(-side if y else 1, side+1):
                offset = WIDTH*y+x
                seq = []
                for j in range(LENGTH):
                    n = 1+offset*scale**j
                    prime = bool(fmpz(n).is_prime())
                    assert prime == viewed[index, j]
                    if prime:
                        seq.append(n)
                if len(seq) == LENGTH:
                    yield scale, x, y, tuple(seq)
                index += 1
        assert index == len(viewed)


def wrapped(length):
    """For a/b in lowest terms, every initial distance must contain b^(length-1)."""
    total = remaining = 0
    hits = []
    a = 2
    while (limit := (LAST-1)//a**(length-1)):
        for b in range(1, a):
            if gcd(a, b) != 1:
                continue
            scales = [a**j * b**(length-1-j) for j in range(length)]
            eligible = np.ones(limit+1, bool)
            eligible[0] = False
            for p in PRIMES:
                if p > 251:
                    break
                for c in scales:
                    if c % p == 0:
                        continue
                    start = -pow(c, -1, p) % p
                    if 1+start*c == p:
                        start += p
                    eligible[start::p] = False
            total += limit
            remaining += int(eligible.sum())
            for k in np.flatnonzero(eligible).tolist():
                if all(fmpz(1+c*k).is_prime() for c in scales):
                    hits.append((a, b, k))
        a += 1
    print("With wraps, length, starts, survivors through 251, hits", length, total, remaining, hits)
    return hits


def independent_sevens():
    """Use the viewer on the two endpoints and trial division for the five interiors."""
    data = viewer_rows(f"""
        const found=[];
        function gcd(a,b) {{
            while (b) [a,b]=[b,a%b];
            return a;
        }}
        for(let a=2;a**6<last;a++) {{
            const limit=Math.floor((last-1)/a**6);
            for(let b=1;b<a;b++) {{
                if(gcd(a,b)!==1) continue;
                const start=primeProgression(1+limit*b**6,limit,b**6);
                const end=primeProgression(1+limit*a**6,limit,a**6);
                for(let i=limit-1;i>=0;i--) {{
                    if(!start[i] || !end[i]) continue;
                    const k=limit-i;
                    let n=1+k*b**6;
                    let pass=true;
                    for(let j=1;j<6 && pass;j++) {{
                        n=1+(n-1)/b*a;
                        for(const p of small) {{
                            if(p*p>n) break;
                            if(n%p===0) {{
                                pass=false;
                                break;
                            }}
                        }}
                    }}
                    if(pass) found.push([a,b,k]);
                }}
            }}
        }}
        process.stdout.write(JSON.stringify(found));
    """)
    return [tuple(seed) for seed in loads(data)]


def replay():
    assert C == 16383 and LAST == 536838145
    hits = list(runs())
    assert Counter(a for a, x, y, seq in hits) == {2: 18, 3: 2, 4: 2, 5: 1, 6: 1}
    assert len({(a, seq[0]) for a, x, y, seq in hits}) == 24
    total = sum(2*s*(s+1) for a in range(2, 12) for s in [C//a**4])
    print("Starting positions, pixels, prime runs", total, LENGTH*total, len(hits))
    continued = Counter()
    for a, x, y, seq in hits:
        beyond = []
        n = seq[-1]
        while True:
            n = 1+a*(n-1)
            if not fmpz(n).is_prime():
                break
            beyond.append(n)
        if beyond:
            assert max(abs(x), y)*a**5 > C
        if a == 2:
            assert (seq[0]-1) % 30 == 0
        continued[len(beyond)] += 1
        print(a, x, y, seq, "additional primes", beyond, "first composite", n)
    print("Numerical extensions by length", continued)
    assert continued == {0: 19, 1: 3, 2: 2}
    sevens = wrapped(7)
    assert len(sevens) == 8 and sevens == independent_sevens()
    assert not wrapped(8)
    for a, b, k in sevens:
        final = k*a**6
        assert final % b or 1+final//b*a > LAST or not fmpz(1+final//b*a).is_prime()
    # Verify that both lists displayed by the HTML exactly match the searches.
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    def seeds(name):
        start = source.index("const "+name+"=")+len("const "+name+"=")
        return loads(source[start:source.index(".map(", start)])
    assert seeds("primeRays") == [[a, x, y] for a, x, y, seq in hits]
    assert seeds("wrappedRuns") == [list(row) for row in sevens]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    replay()
