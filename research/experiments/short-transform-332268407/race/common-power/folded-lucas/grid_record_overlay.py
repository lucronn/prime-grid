"""Project the signed strip onto two rows in the both-directions Prime Grid viewer."""
from csv import writer
from fractions import Fraction
from hashlib import sha256
from math import isqrt, prod
from sys import argv
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
import numpy as np

from grid_record_pixels import GRID, LAST, WIDTH, small_primes, viewer_rows
from grid_record_strip import A, P, S, V, kernel, load_mask, sieve, sparse

LEFT = 152_509_831
RIGHT = 246_682_195
DX, DY = 6, 2874
C = WIDTH//2
MIRROR = -752_368
EXAMPLE = -19_050_657
OUTPUT = GRID.with_name("Prime Grid mirror matches.csv")


def placements():
    """Two labels 2v+x, 2v+y. Assign each split root to one of the two labels."""
    residues = [(1, 1)]
    modulus = 2
    for q in small_primes(71):
        if q == 2:
            continue
        roots = [v for v in range(q) if not sparse(A, P, S, v, q)]
        if not roots:
            continue
        choices = [(-2*v) % q for v in roots]
        pairs = list(zip(choices, reversed(choices)))
        inverse = pow(modulus, -1, q)
        residues = [(x + (u-x)*inverse % q*modulus, y + (w-y)*inverse % q*modulus)
                    for x, y in residues for u, w in pairs]
        modulus *= q
        if q == 47:
            eligible = [(x, y) for x, y in residues if 2*V+71 < x < y <= LAST-2*V]
            assert len(eligible) == 10
            def horizontal(pair):
                step = (pair[1]-pair[0]) % WIDTH
                return min(step, WIDTH-step)
            assert min(eligible, key=horizontal) == (LEFT, RIGHT)
            assert RIGHT-LEFT == DY*WIDTH+DX
            print("admissible placements and minimum horizontal displacement",
                  len(eligible), horizontal((LEFT, RIGHT)))
        if q == 71:
            assert not any(2*V+71 < x < y <= LAST-2*V for x, y in residues)
    return eligible


def local_ratio(pair):
    """Compare complete residue periods after the common screen through 47."""
    ratio = Fraction(1)
    for q in small_primes(isqrt(pair[1]+2*V)):
        if q <= 47 or q%8 not in (1, 7):
            continue
        excluded = {-c*pow(2, -1, q) % q for c in pair}
        common = sum(sparse(A, P, S, r, q) == 0 for r in excluded)
        remaining = q-len(excluded)
        ratio *= Fraction(q*(remaining+common-2), remaining*(q-2))
    return ratio


def coordinates(label):
    row, col = divmod(LAST-label, WIDTH)
    return 2*C-col, 2*C-row


def viewer_matches(pair=(LEFT, RIGHT)):
    """Read both halves with the HTML's own functions. Keep each signed shift once."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    x0, x1 = pair
    dy, dx = divmod(x1-x0+WIDTH//2, WIDTH)
    dx -= WIDTH//2
    program = f"""
    const W={WIDTH}, C={C}, both=true, x0={x0}, x1={x1}, V={V}, dx={dx}, dy={dy};
    {mapping}
    """ + """
    const chunk=1<<19;
    for(let start=-V;start<=V;start+=chunk){
        const stop=Math.min(V+1,start+chunk);
        const low=primeProgression(x0+2*(stop-1),stop-start,2);
        const high=primeProgression(x1+2*(stop-1),stop-start,2);
        const hits=[];
        for(let v=start;v<stop;v++){
            const j=stop-1-v;
            if(!low[j] || !high[j]) continue;
            const label=x0+2*v;
            const x=2*C-(last-label)%W, y=2*C-Math.floor((last-label)/W);
            if(x+dx<0 || x+dx>=W) continue;
            if(numberAt(x,y)!==label || numberAt(2*C-x,2*C-y)!==label ||
               numberAt(x+dx,y+dy)!==x1+2*v || numberAt(2*C-x-dx,2*C-y-dy)!==x1+2*v)
                throw Error("Viewer geometry mismatch");
            hits.push(v);
        }
        process.stdout.write(Buffer.from(new Int32Array(hits).buffer));
    }
    """
    data = np.frombuffer(viewer_rows(program), "<i4")
    assert (data[1:] > data[:-1]).all()
    if pair == (LEFT, RIGHT):
        assert sha256(data).hexdigest() == "d403d61e11bec94b919f1a3e351ead96edaa77fc781db0441236d45976267e99"
    print("pixel pairs and SHA256", len(data), sha256(data).hexdigest())
    return data


def ranking(choices, shallow, final):
    ranked = sorted((local_ratio(pair), pair) for pair in choices)
    ratio, chosen = ranked[-1]
    assert chosen == (106_539_193, 292_652_833)
    assert ratio < Fraction(101, 100)
    print("model ratios, narrow and best", float(local_ratio((LEFT, RIGHT))), float(ratio))
    data = viewer_matches(chosen)
    assert sha256(data).hexdigest() == "770c0a77ea7f0d1b05bee080de881750c37019746a6a5382d02866795cacfcd0"
    assert all(np.all(data % q != r) for q in small_primes(47)
               for r in range(q) if not sparse(A, P, S, r, q))
    for title, side in (("negative", data[data<0]), ("positive", data[data>0]), ("all", data)):
        prior = int(shallow[V+side].sum())
        passed = int(final[V+side].sum())
        print("model choice", title, len(side), prior, passed,
              f"{passed/len(side):.6%}", f"{passed/prior:.6%}")


def window():
    """Exclude placements where moving six columns would wrap to another row."""
    flags = np.ones(2*V+1, np.uint8)
    for x in range(WIDTH-DX, WIDTH):
        first = (x+LAST-LEFT+2*V+1)*pow(2, -1, WIDTH) % WIDTH
        flags[first::WIDTH] = 0
    for v in range(-V, -V+WIDTH):
        assert bool(flags[v+V]) == (coordinates(LEFT+2*v)[0]+DX < WIDTH)
    return flags


def aligned(flags):
    for q in small_primes(47):
        if q != 3 and q%8 not in (1, 7):
            assert all(sparse(A, P, S, r, q) for r in range(q))
            continue
        for r in range(q):
            hit = not sparse(A, P, S, r, q)
            assert hit == ((LEFT+2*r)*(RIGHT+2*r) % q == 0)
            if hit:
                flags[(r+V)%q::q] = 0


def compare(data, shallow, final):
    # Compare the same geometry before and after each level of screening.
    inside = window()
    mask = inside.copy()
    aligned(mask)
    assert mask[data+V].all()
    assert not np.any(final > shallow)
    assert not np.any((shallow & inside) > mask)
    for title, lo, hi in (("negative", -V, 0), ("positive", 1, V+1), ("all", -V, V+1)):
        group = slice(V+lo, V+hi)
        selected = data[(data>=lo) & (data<hi)]+V
        for name, values in (("all", inside), ("through 47", mask), ("overlap", None)):
            if values is None:
                raw = len(selected)
                prior = int(shallow[selected].sum())
                kept = int(final[selected].sum())
            else:
                valid = values[group]
                raw = np.count_nonzero(valid)
                prior = np.count_nonzero(valid & shallow[group])
                kept = np.count_nonzero(valid & final[group])
            print(title, name, raw, prior, kept, f"{kept/raw:.6%}", f"{kept/prior:.6%}")


def mirror_optimum():
    """Prove the best center for the through-19 screen, with both row seams."""
    primes = list(small_primes(19))[1:]
    period = prod(primes)
    assert period == 4_849_845
    assert (LEFT+RIGHT+2*MIRROR) % period == 0
    assert abs(MIRROR)*2 < period
    allowed = np.ones(period, np.uint8)
    on_grid = window()
    for q in primes:
        inv = pow(2, -1, q)
        forbidden = {-c*inv % q for c in (LEFT, RIGHT)}
        for k in range(q):
            other = {(k-v) % q for v in forbidden}
            if k == MIRROR % q:
                assert forbidden == other
            else:
                assert 17*(q-len(forbidden | other)) <= 16*(q-len(forbidden))
        for r in forbidden:
            allowed[r::q] = 0
            on_grid[(V+r)%q::q] = 0
    total = int(allowed.sum())
    assert total == 918_000
    # At most eight whole or partial periods for the smaller member of each pair.
    upper = ((V+period-1)//period)*total*16//17
    assert upper == 6_912_000
    counts = []
    first = -2*V + (MIRROR+2*V) % period
    for k in range(first, 2*V, period):
        lo, end = max(-V, k-V), (k+1)//2
        if lo >= end:
            continue
        cycles, tail = divmod(end-lo, period)
        count = cycles*total + int(np.roll(allowed, -lo % period)[:tail].sum())
        counts.append((count, k))
    counts.sort(reverse=True)
    assert counts[:2] == [(7_007_119, MIRROR), (6_690_538, 4_097_477)]
    end = V+MIRROR//2
    exact = np.count_nonzero(on_grid[:end] & on_grid[end+1:2*end+1][::-1])
    assert exact == 7_004_721 and exact > max(upper, counts[1][0])
    print("through 19, best with seams excluded, upper bound for other centers", exact, upper)


def reflected(data, final, k):
    left = data[data < (k+1)//2]
    pairs = left[np.isin(k-left, data, assume_unique=True, kind="sort")]
    passed = pairs[(final[V+pairs] & final[V+k-pairs]) != 0]
    return pairs, passed


def export(passed):
    """Record the four coordinates in the same order as the magnified rows."""
    columns = ("upper_1", "upper_2", "lower_1", "lower_2")
    fields = [f"{name}_{field}" for name in columns for field in ("prime", "x", "y")]
    with OUTPUT.open("w", newline="") as stream:
        table = writer(stream)
        table.writerow(["v", "w", "repeats_6_right", *fields])
        starts = set(map(int, passed))
        for v in map(int, passed):
            w = MIRROR-v
            row = [v, w, int(v+3 in starts)]
            for upper, label in ((True, RIGHT+2*w), (True, LEFT+2*w),
                                 (False, LEFT+2*v), (False, RIGHT+2*v)):
                x, y = coordinates(label)
                if upper:
                    x, y = 2*C-x, 2*C-y
                assert fmpz(label).is_prime()
                assert label == 1+abs(WIDTH*(y-C)+x-C)
                row.extend((label, x, y))
            table.writerow(row)
    print(OUTPUT)


def mirrors(data, final):
    for k, expected in ((0, (7431, 296)), (MIRROR-1, (3767, 158)),
                        (MIRROR, (61_356, 2494)), (MIRROR+1, (3819, 197))):
        pairs, passed = reflected(data, final, k)
        assert (len(pairs), len(passed)) == expected
        print("mirror sum, four primes, both candidates survived", k, *expected)
        if k == MIRROR:
            assert len(np.intersect1d(pairs, pairs-3)) == 210
            assert np.intersect1d(passed, passed-3).tolist() == [EXAMPLE]
            for v in (EXAMPLE, EXAMPLE+3):
                for r in (v, k-v):
                    assert all(fmpz(label+2*r).is_prime() for label in (LEFT, RIGHT))
                    print("shift, prime labels", r, LEFT+2*r, RIGHT+2*r)
            if "--export" in argv:
                export(passed)


def examples(data, final):
    kept = data[final[data+V] != 0]
    for line in (data, kept):
        both = np.isin(line+3, line) & np.isin(line+6, line)
        starts = line[both]
        print("starts of three at stride 3", len(starts), starts[:6].tolist())
    near = kept[np.argsort(abs(kept))[:5]]
    print("nearest matches left after trial division", near.tolist())
    for v in map(int, near):
        assert all(fmpz(x+2*v).is_prime() for x in (LEFT, RIGHT))
        print(v, LEFT+2*v, RIGHT+2*v, coordinates(LEFT+2*v))
    assert -252 in data and not sparse(A, P, S, -252, 71) and not final[V-252]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    ctx.threads = 1
    choices = placements()
    mirror_optimum()
    data = viewer_matches()
    final = load_mask()
    with TemporaryDirectory() as folder:
        shallow = sieve(kernel(folder), A, P, S, (1 << 20,))
    compare(data, shallow, final)
    mirrors(data, final)
    examples(data, final)
    ranking(choices, shallow, final)
