"""Measure exact diagonal prime overlaps on both halves of Prime Grid."""
from json import dumps
from math import gcd

from flint import ctx, fmpz

from grid_companion_powers import viewer_sieve
from mersenne_grid_selection import GRID, LAST, WIDTH


def positions(h=0):
    """Yield (d or x, a, b, column of b, row of b, step) on the upper half."""
    s = (WIDTH+1)//4
    assert s == 8192 and h >= 0
    stop = 2*s-h if h else s//3+1
    for t in range(1, stop, 2):
        if h:
            a = 2*(2*s-h)**2-t*t
            b = 2*(2*s+h)**2-t*t
            step = 4*h
        else:
            a = 8*s*s-(2*s+t)**2
            b = 8*s*s-(2*s-t)**2
            step = 2*t
        assert b-a == step*(WIDTH+1)
        if not 1 < a < b <= LAST:
            continue
        row, col = divmod(LAST-b, WIDTH)
        if col+step < WIDTH:
            assert divmod(LAST-a, WIDTH) == (row+step, col+step)
            yield t, a, b, col, row, step


def viewer_pairs(h=0):
    """Verify each pixel in both directions and retain one row per pair."""
    pairs = list(positions(h))
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    factor = source[source.index("function smallFactor("):source.index("function describe(")]
    program = f"""
    const W={WIDTH}, C=(W-1)/2, both=true;
    {mapping}
    {factor}
    const pairs={dumps(pairs)};
    """ + """
    const result=[];
    function pixel(n,x,y) {
        if(numberAt(x,y)!==n || numberAt(2*C-x,2*C-y)!==n)
            throw Error("Mirrored pixel mismatch");
        const p=smallFactor(n);
        result.push(p===0 ? 2 : Number(p>47));
    }
    for(const [t,a,b,x,y,step] of pairs) {
        pixel(a,x+step,y+step);
        pixel(b,x,y);
    }
    process.stdout.write(Buffer.from(result));
    """
    flags = viewer_sieve(LAST, program)
    assert len(flags) == 2*len(pairs)
    wheel = int(fmpz.primorial_ui(47))
    for pair, left, right in zip(pairs, flags[::2], flags[1::2], strict=True):
        _, a, b, *_ = pair
        for n, flag in ((a, left), (b, right)):
            assert (flag == 2) == bool(fmpz(n).is_prime())
            assert (flag > 0) == (gcd(n, wheel) == 1)
        yield pair, left == 2, right == 2, bool(left and right)


def report(h=0):
    rows = list(viewer_pairs(h))
    label = f"h={h}" if h else "s=8192"
    for title, subset in (("all", rows), ("both clear 47", [r for r in rows if r[3]])):
        n = len(subset)
        left = sum(r[1] for r in subset)
        right = sum(r[2] for r in subset)
        both = sum(r[1] and r[2] for r in subset)
        expected = left*right/n
        print(label, title, "pairs, prime a, prime b", n, left, right,
              f"both {both} ({both/n:.4%}), independent {expected:.2f} ({expected/n:.4%})")
        if not h and title == "all":
            assert (n, both) == (1256, 27)
    t, a, b, x, y, step = next(pair for pair, p, q, _ in rows if p and q)
    print(label, "x" if h else "d", t, "prime pair a, b", a, b,
          "upper pixels b to a", (x, y), (x+step, y+step))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for independent verification")
    ctx.threads = 1
    for offset in range(5):
        report(offset)
