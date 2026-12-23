"""Prime Grid: recover a two-pixel spacing and test the midpoint candidates."""
from hashlib import sha256
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_record_linear import RECORD, S
from grid_record_pixels import GRID, LAST, WIDTH, cpu, small_primes, viewer_rows

D = 8_195_788
DY, DX = divmod(D, WIDTH)
C = WIDTH // 2
START, STOP = DY, C - DY
FIRST = LAST - (STOP-1)*WIDTH - (WIDTH-1-DX)
FINAL = LAST - START*WIDTH - DX
BASE = FIRST + (3-FIRST) % 6
LENGTH = (FINAL-BASE)//6 + 1
DEPTH = (1 << 20)-1


def coefficient(q):
    value = pow(2, S, q)*(pow(2, RECORD, q)-1)**2 % q
    check = pow(2, S+2*RECORD, q)-pow(2, S+RECORD+1, q)+pow(2, S, q)
    assert value == check % q
    return value


def discover():
    """All offsets aligning each successive pair of roots."""
    offsets, modulus = [0], 1
    for q in small_primes(73):
        if q == 2:
            continue
        roots = [r for r in range(q) if (coefficient(q)*r*r-1) % q == 0]
        assert len(roots) == (2 if q % 8 in (1, 7) else 0)
        if not roots:
            continue
        inv = pow(modulus, -1, q)
        offsets = [x + modulus*((r-x)*inv % q) for x in offsets for r in roots]
        modulus *= q
        print("aligned through, modulus, minimum half-gap", q, modulus, min(offsets))
        if q == 71:
            assert [x for x in offsets if x <= LAST//2] == [D]
            assert modulus > LAST
        if q == 73:
            assert min(offsets) > LAST//2
    assert FIRST-D > 151 and FINAL+D == LAST
    ctx.prec = 110
    for label in (FIRST, FINAL):
        log10 = ((S+2*RECORD)*arb(2).log()+2*arb(label).log())/arb(10).log()
        digits = int(log10.floor().unique_fmpz())+1
        assert digits-1 + arb(2)**-80 < log10 < digits - arb(2)**-80
        print("label bound, digits", label, digits)
    assert S % 2 and S+2*LAST.bit_length()+3 < RECORD//2


def pairs():
    """Read two translated strips from the actual viewer, keeping complete rows."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    program = f"""
    const W={WIDTH}, C={C}, both=true, dx={DX}, dy={DY}, d={D};
    {mapping}
    """ + """
    for(let y=dy;y<C-dy;y++){
        const high=last-y*W-dx;
        const count=W-2*dx;
        // Each pair midpoint is odd and a multiple of 3.
        const skip=(high-3)%6, n=high-skip;
        const size=Math.ceil((count-skip)/6);
        const lo=primeProgression(n-d,size,6), hi=primeProgression(n+d,size,6);
        const hits=[];
        for(let i=0;i<size;i++){
            if(!lo[i] || !hi[i]) continue;
            const x=dx+skip+6*i, a=n-6*i;
            for(const sign of [-1,0,1]){
                const xx=x-sign*dx, yy=y-sign*dy;
                if(numberAt(xx,yy)!==a+sign*d ||
                   numberAt(2*C-xx,2*C-yy)!==a+sign*d)
                    throw Error("Grid coordinate mismatch");
            }
            hits.push(a);
        }
        process.stdout.write(Buffer.from(new Uint32Array(hits).buffer));
    }
    """
    data = np.frombuffer(viewer_rows(program), "<u4")[::-1].copy()
    assert np.all(data[1:] > data[:-1]) and np.all(data % 6 == 3)
    assert data[0] >= BASE and data[-1] <= FINAL
    assert sha256(data).hexdigest() == "c02bc61c8ee746e8f5dfce0e2ae1606af983e86522ea3997b2ee139a12f29825"
    print("midpoints, first, last, SHA256", len(data), data[0], data[-1], sha256(data).hexdigest())
    return data


def verify_pixels(data):
    """Replay both prime masks over all eligible centers by independent strikes."""
    flags = bytearray([1])*LENGTH
    for q in small_primes(23_169):
        if q <= 3:
            continue
        for shift in (-D, D):
            low = max(0, (q*q - BASE - shift + 5)//6)
            first = low + ((-BASE-shift)*pow(6, -1, q)-low) % q
            if first < LENGTH:
                flags[first::q] = bytes(1+(LENGTH-1-first)//q)
    line = np.frombuffer(flags, np.uint8)
    count = 0
    for start, stop in row_indices():
        count += np.count_nonzero(line[start:stop])
    assert count == len(data) and line[(data-BASE)//6].all()
    print("independently matched all pairs", count)


def row_indices():
    for y in range(START, STOP):
        high = LAST - y*WIDTH - DX
        low = high - (WIDTH-1-2*DX)
        yield (low-BASE+5)//6, (high-BASE)//6+1


def strike(flags, q, c):
    r = int(fmpz(pow(c, -1, q)).sqrtmod(q))
    assert 0 < r < q and c*r*r % q == 1
    for root in (r, q-r):
        first = (root-BASE)*pow(6, -1, q) % q
        flags[first::q] = bytes(1+(LENGTH-1-first)//q)


def screen(data):
    """Use the same center coordinates for the baseline and overlapping pixels."""
    flags = bytearray([1])*LENGTH
    arr = np.frombuffer(flags, np.uint8)
    index = (data-BASE)//6
    inside = sum(stop-start for start, stop in row_indices())
    aligned = []
    print("cutoff, all eligible, matched, match rate / base rate")
    print(1, inside, len(index), 1)
    checks = (71, 73, 151, 997, 23_169, DEPTH)
    prior = 0
    primes = iter(small_primes(DEPTH))
    q = next(primes)
    for limit in checks:
        while q <= limit:
            if q % 8 in (1, 7):
                c = coefficient(q)
                if c*D**2 % q == 1:
                    aligned.append(q)
                strike(flags, q, c)
            q = next(primes, DEPTH+1)
        total = sum(np.count_nonzero(arr[i:j]) for i, j in row_indices())
        matched = np.count_nonzero(arr[index])
        if limit == 71:
            assert matched == len(data)
            prior = total
            protected = prior
            for shift in (-D, D):
                first = (shift-BASE)*pow(6, -1, 151) % 151
                protected -= sum(np.count_nonzero(arr[i+(first-i)%151:j:151])
                                 for i, j in row_indices())
                assert not np.any(data % 151 == shift % 151)
            print("all eight aligned factors only", protected)
        if limit == 73:
            hit = int(data[np.flatnonzero(arr[index] == 0)[0]])
            assert (coefficient(73)*hit**2-1) % 73 == 0
            assert all(fmpz(a).is_prime() for a in (hit-D, hit+D))
            print("counterexample at 73", hit-D, hit, hit+D)
        print(limit, total, matched, round(matched*inside/(len(index)*total), 6))
    selected = data[arr[index] != 0]
    assert aligned == [7, 17, 23, 31, 41, 47, 71, 151]
    assert (inside, prior, protected) == (65_361_193, 31_141_222, 30_722_180)
    assert (total, matched) == (9_790_249, 454_198)
    assert sha256(selected).hexdigest() == "a3e32ef3ea0185b9b721a6c72b063efbabe348864ba144df62367fd2bf68a0d1"
    print("after 71, matched vs all", matched/len(data), total/prior, matched*prior/(len(data)*total))
    print("after all eight", matched/len(data), total/protected, matched*protected/(len(data)*total))
    print("aligned factors of N_D", aligned)
    print("surviving midpoint SHA256", sha256(selected).hexdigest())
    return selected, arr


def runs(data):
    """Consecutive step-six midpoints within one physical row."""
    assert not np.any(data[3:] - data[:-3] == 18)
    first = np.flatnonzero(data[2:] - data[:-2] == 12)
    starts = data[first]
    return starts[(LAST-starts) % WIDTH >= DX+12]


def main():
    ctx.threads = 1
    begin = cpu()
    discover()
    data = pairs()
    print("viewer CPU s", round(cpu()-begin, 3))
    verify_pixels(data)
    started = process_time()
    selected, _ = screen(data)
    assert (len(runs(data)), len(runs(selected))) == (419, 17)
    print("three adjacent matches before and after screening", len(runs(data)), len(runs(selected)))
    print("all surviving starts", runs(selected).tolist())
    print("screen, total CPU s", round(process_time()-started, 3), round(cpu()-begin, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    main()
