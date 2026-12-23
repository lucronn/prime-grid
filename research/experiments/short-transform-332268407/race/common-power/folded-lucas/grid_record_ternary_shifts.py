"""Choose shifts from modular spacing alone, then count true overlaps using the viewer."""
from hashlib import sha256
from math import prod
from time import monotonic

from flint import ctx, fmpz
import numpy as np

from grid_record_pixels import GRID, LAST, WIDTH, viewer_rows

HEIGHT = WIDTH//2
DIRECTIONS = {"horizontal": (1, 0), "vertical": (0, 1), "down-right": (1, 1), "down-left": (-1, 1)}
SMALL = (2, 3, 5, 7, 11, 13)


def area(dx, dy):
    return (WIDTH-abs(dx))*(HEIGHT-dy)


def predict(dx, dy):
    """Wheel scores for prime density and total count, preferring the smallest tie."""
    unit = dx+WIDTH*dy
    best_total = best_rate = (0, 0)
    for k in range(1, HEIGHT if dy else WIDTH):
        d = k*unit
        score = prod(p-1 if d % p == 0 else p-2 for p in SMALL)
        best_rate = max(best_rate, (score, -k))
        best_total = max(best_total, (score*area(dx*k, dy*k), -k))
    return -best_total[1], -best_rate[1]


def read():
    """One bit per screen column. No midline and no repetition of the lower half."""
    stride = (WIDTH+7)//8
    raw = viewer_rows(f"""
        const W={WIDTH}, height={HEIGHT}, stride={stride};
        const mask=Buffer.alloc(height*stride);
        const composite=new Uint8Array(W);
        for(let y=0; y<height; y++){{
            sieveRow(last-W*y,W,composite);
            for(let x=y&1; x<W; x+=2){{
                if(!composite[x]) mask[y*stride+(x>>>3)] |= 1<<(x&7);
            }}
        }}
        process.stdout.write(mask);
    """)
    assert len(raw) == HEIGHT*stride
    assert sha256(raw).hexdigest() == "b8df71611e5c0cfd587ff1841fdbc446d7b05b86062739d57acbbe6dc66cf15a"
    rows = [int.from_bytes(raw[i:i+stride], "little") for i in range(0, len(raw), stride)]
    assert all(row.bit_length() <= WIDTH for row in rows)
    for y in (0, 1, HEIGHT//2, HEIGHT-1):
        for x in range(0, WIDTH, 31):
            assert (rows[y] >> x) & 1 == int(fmpz(LAST-y*WIDTH-x).is_prime())
    print("Upper pixels, primes, packed digest", HEIGHT*WIDTH, sum(row.bit_count() for row in rows),
          sha256(raw).hexdigest())
    return rows


def count(rows, dx, dy):
    """Intersection of two rows using only columns in both windows."""
    src, dst = rows[:HEIGHT-dy], rows[dy:]
    if dx < 0:
        src, dst = dst, src
    return sum((a & (b >> abs(dx))).bit_count() for a, b in zip(src, dst, strict=True))


def verify(rows, dx, dy):
    """Check displacements near both horizontal boundaries by direct indexed tests."""
    start = max(0, -dx)
    end = WIDTH-max(0, dx)
    for y in (0, HEIGHT-dy-1):
        a, b = rows[y], rows[y+dy]
        expected = 0
        while a:
            low = a & -a
            x = low.bit_length()-1
            if start <= x < end:
                expected += (b >> (x+dx)) & 1
            a ^= low
        exact = (rows[y] & (b >> dx if dx >= 0 else b << -dx)).bit_count()
        assert exact == expected


def column_counts(rows, shift):
    """Sum matching bits per column, storing each binary digit in a separate mask."""
    planes = [0]*HEIGHT.bit_length()
    for row in rows:
        carry = row & (row >> shift)
        bit = 0
        while carry:
            planes[bit], carry = planes[bit] ^ carry, planes[bit] & carry
            bit += 1
    sums = np.zeros(WIDTH-shift, np.int32)
    for i, plane in enumerate(planes):
        data = np.frombuffer(plane.to_bytes((WIDTH+7)//8, "little"), np.uint8)
        sums += np.unpackbits(data, count=len(sums), bitorder="little").astype(np.int32) << i
    assert sums.sum() == count(rows, shift, 0)
    return sums


def strips(rows, shift):
    """Score complete six-column strips aligned with the upper purple separators."""
    assert shift % 7 == 0 and WIDTH % 7 == 0
    upper = column_counts(rows, shift)
    mid = np.frombuffer(viewer_rows(f"""
        const line=primeProgression({HEIGHT+1},{HEIGHT+1},1);
        process.stdout.write(Buffer.concat([line,line.slice(0,-1).reverse()]));
    """), np.uint8)
    assert len(mid) == WIDTH and mid[HEIGHT] == 0
    full = upper + upper[::-1] + (mid[:-shift] & mid[shift:])
    scores = np.convolve(full, np.ones(6, np.int32), mode="valid")
    starts = np.arange(LAST % 7+1, len(scores)-1, 7)
    winner = int(starts[scores[starts].argmax()])
    hits = int(scores[winner])
    print("Shift, aligned starts, best start, target, hits", shift, len(starts),
          winner, winner+shift, hits)
    return winner, hits


def replay_strip(start, shift, hits):
    """Ask the HTML's actual strip builder for all 12 complete columns."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    line = source[source.index("function lineX("):source.index("function lineIndex(")]
    prime = source[source.index("function primeLine("):source.index("function railLower(")]
    out = viewer_rows(f"""
        const W={WIDTH}, C=(W-1)/2, both=true, downward=false, column=true;
        const rowCount=W, diagonalAxis=null;
        function lineCount(){{ return W; }}
        {line}
        {prime}
        const matches=[];
        for(let x={start}; x<{start+6}; x++){{
            const a=primeLine(x), b=primeLine(x+{shift});
            for(let y=0; y<W; y++) if(a[y] && b[y]) matches.push(x,y);
        }}
        process.stdout.write(Buffer.from(new Uint16Array(matches).buffer));
    """)
    cells = np.frombuffer(out, "<u2").reshape(-1, 2)
    assert len(cells) == hits
    if shift == 30030:
        assert (start, hits) == (1062, 3348)
        assert np.count_nonzero((cells[:, 1] >= 15609) & (cells[:, 1] < 15637)) == 13
    pairs = []
    for x, y in cells.tolist():
        key = WIDTH*(y-HEIGHT)+x-HEIGHT
        a, b = 1+abs(key), 1+abs(key+shift)
        assert fmpz(a).is_prime() and fmpz(b).is_prime()
        pairs.append((a, b))
    print("Verified example x, y, prime pair", cells[0].tolist(), pairs[0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = monotonic()
    selected = {name: predict(*direction) for name, direction in DIRECTIONS.items()}
    print("Preselected total, density", selected)
    assert list(selected.values()) == [(2310, 30030), (330, 4290), (1155, 15015), (385, 5005)]
    rows = read()
    results = {}
    for name, (ux, uy) in DIRECTIONS.items():
        wide, dense = selected[name]
        tests = [1 if ux and uy else 2, wide, dense-2, dense]
        if name == "down-right":
            tests.append(15)
        for k in tests:
            dx, dy = k*ux, k*uy
            verify(rows, dx, dy)
            n = count(rows, dx, dy)
            results[name, k] = n
            positions = area(dx, dy)
            print(name, k, positions, n, f"{n/positions:.7%}")
    assert results["down-right", 15] == 5217978
    assert results["down-right", 15015] == 374400
    assert results["vertical", 330] == 7079515
    for shift in (14, *selected["horizontal"]):
        x, hits = strips(rows, shift)
        replay_strip(x, shift, hits)
    print("Wall seconds including viewer", round(monotonic()-start, 3))
