"""Replay the exact 41-million screen on both directions of Prime Grid."""
from hashlib import sha256
from math import isqrt, log, log1p, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import arb, ctx, fmpz
import numpy as np

from grid_companion_powers import viewer_sieve
from grid_seven_record import RECORD
from grid_strip_holdout import small_primes
from mersenne_grid_selection import GRID, LAST, WIDTH
from principal_factorial_screen import cpu, remainder_tree

LIMIT = isqrt(LAST)
SCREEN = 41_000_000
DEEP = 42_000_000
BITS = 59_633_099
DIAGONAL = WIDTH-1


def multiplier():
    """Least H >= 2^BITS divisible by M with H P² = 1 modulo S."""
    small = fmpz.primorial_ui(LIMIT)
    medium = fmpz.primorial_ui(SCREEN) // small
    mersenne = pow(fmpz(2), RECORD, small)-1
    inverse = pow((medium % small)*mersenne**2, -1, small)
    base = fmpz(1) << BITS
    quotient = (base+medium-1)//medium
    scale = quotient + (inverse-quotient) % small
    h = medium*scale
    assert base <= h < base + medium*small
    assert medium*small < (base >> 400_000)
    assert (h % small)*mersenne**2 % small == 1
    assert (small.bit_length(), medium.bit_length()) == (33_224, 59_110_095)
    print("S, M, t, H bit lengths", *(x.bit_length() for x in (small, medium, scale, h)))
    digest = sha256(int(scale).to_bytes((scale.bit_length()+7)//8, "big")).hexdigest()
    assert digest == "12a8e098a8662feb6eb63d8d2752bac7574e79345fd938dff97528a1e3100d05"
    print("SHA-256 of t, unsigned big endian", digest)
    return h


def size_and_powers():
    ctx.prec = 112
    # Relative error from replacing P by 2^p and H by 2^BITS is below 2^-100.
    log2 = arb(2).log()
    for n, digits in ((LIMIT+1, 100_000_001), (LAST, 100_000_009)):
        bits = (2*RECORD+BITS) + arb(n*n-1).log()/log2
        decimal = bits*log2/arb(10).log()
        assert digits-1+arb(2)**-90 < decimal < digits-arb(2)**-90
        assert bits < 332_192_840
        print("n, decimal digits", n, digits)
    assert BITS+59 < 60_000_000 < RECORD-4
    assert 5*60_000_001 < 332_192_809
    assert pow(2, RECORD, 7) != 2
    upper = (SCREEN-1)//22
    exceptions = 8*((upper+14)//15)
    lower = 59_110_094-26*exceptions
    assert exceptions == 993_944 and 11*lower > 332_192_840
    print("Bounds for exceptions and forced product bits", exceptions, lower)


def coefficients(h):
    """Reduce the common multiplier once for both choices of spacing."""
    flags = np.ones(DEEP-SCREEN, bool)
    for q in small_primes(isqrt(DEEP)):
        flags[(-SCREEN-1) % q::q] = False
    primes = np.flatnonzero(flags)+SCREEN+1
    remainders = remainder_tree(primes, h)
    result = []
    for index, (prime, rem) in enumerate(zip(primes, remainders, strict=True)):
        q = int(prime)
        d = pow(2, RECORD, q)
        c = int(rem)*(d-1)**2 % q
        if index % 10_000 == 0:
            reduced = pow(2, RECORD % (q-1), q)
            assert c == int(h % q)*(reduced-1)**2 % q
            print("q, H mod q, C mod q", q, int(rem), c)
        if c:
            result.append((q, 1-pow(c, -1, q)))
    print("Deeper primes and nonzero coefficients", len(primes), len(result))
    return result


def extra_factors(residues, delta):
    """Enumerate n hit at q in (SCREEN, DEEP] by completing the square."""
    assert delta % 2 == 0
    positions = []
    factors = []
    roots = 0
    half = delta//2
    for q, target in residues:
        value = (target+half*half) % q
        if pow(value, q//2, q) == q-1:
            continue
        root = int(fmpz(value).sqrtmod(q))
        for r in sorted({(root-half) % q, (-root-half) % q}):
            assert (r*(r+delta)-target) % q == 0
            first = LIMIT+1+(r-LIMIT-1) % q
            row = range(first, LAST+1-delta, q)
            roots += 1
            positions.extend(row)
            factors.extend([q]*len(row))
    values, first = np.unique(np.array(positions, dtype="<u4"), return_index=True)
    divisors = np.array(factors, dtype="<u4")[first]
    print("Spacing, roots, hits with multiplicity, unique hits",
          delta, roots, len(positions), len(values))
    return values, divisors


def viewer_rows(program):
    """Supply the row sieve from the viewer to primeProgression."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    block = source[source.index("function sieveRow("):source.index("const centerComposite")]
    return viewer_sieve(LAST, block+program)


def grid(values, pair_hits):
    """Use the HTML's row sieve and both mirrored coordinates, once per label."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    program = f"""
    const W={WIDTH}, C=(W-1)/2, both=true, limit={LIMIT};
    {mapping}
    """
    with TemporaryDirectory() as folder:
        path = Path(folder) / "positions.u32le"
        values.tofile(path)
        program += f'const data = require("fs").readFileSync({str(path)!r});\n'
        pair_path = Path(folder) / "diagonal.u32le"
        pair_hits.tofile(pair_path)
        program += f'const paired = require("fs").readFileSync({str(pair_path)!r});\n'
        program += """
        const hits=new Uint32Array(data.buffer, data.byteOffset, data.length/4);
        const dual=new Uint32Array(paired.buffer, paired.byteOffset, paired.length/4);
        let index=dual.length-1;
        const combined=[];
        let pos=hits.length-1, prev, second, total=0, count=0;
        const lost=[], pairs=[0,0,0,0], removed=[0,0,0,0];
        for(let y=0; last-y*W>limit; y++){
            const high=last-y*W, length=Math.min(W, high-limit);
            const row=primeProgression(high, length, 1);
            for(let x=0; x<length; x++){
                const n=high-x;
                if(numberAt(x,y)!==n || numberAt(2*C-x,2*C-y)!==n)
                    throw Error("Coordinate mismatch");
                total++;
                const struck=pos>=0 && hits[pos]===n;
                if(struck) pos--;
                const pairedHit=index>=0 && dual[index]===n;
                if(pairedHit) index--;
                if(!row[x]) continue;
                count++;
                if(struck) lost.push(n);
                const horizontal=x>=2 && row[x-2];
                const vertical=y>=2 && second[x];
                const down=y>=1 && x>0 && prev[x-1];
                const up=y>=1 && x+1<W && prev[x+1];
                if(horizontal){ pairs[0]++; if(struck) removed[0]++; }
                if(vertical){ pairs[1]++; if(struck) removed[1]++; }
                if(down){ pairs[2]++; if(struck) removed[2]++; }
                if(up){ pairs[3]++; if(struck) removed[3]++; }
                if(up && pairedHit) combined.push(n);
            }
            second=prev;
            prev=row;
        }
        if(pos!==-1 || index!==-1) throw Error("Unprocessed hit");
        const output=new Uint32Array([total,count,...pairs,...removed,lost.length,
                                      ...lost.reverse(),...combined.reverse()]);
        process.stdout.write(Buffer.from(output.buffer));
        """
        raw = viewer_rows(program)
    result = np.frombuffer(raw, "<u4")
    total, count = map(int, result[:2])
    assert total == LAST-LIMIT
    assert count == 28_191_098-2585
    split = 11+int(result[10])
    lost = result[11:split]
    combined = result[split:]
    expected = values[np.fromiter((fmpz(int(n)).is_prime() for n in values), bool)]
    assert np.array_equal(lost, expected)
    assert sha256(lost).hexdigest() == "c0f009006ca02f816e1280715bebba44737fba76c6125a1e741a8444d89d9ea9"
    allowed = ((LAST-pair_hits) % WIDTH < WIDTH-1) & (pair_hits <= LAST-WIDTH)
    dual = pair_hits[allowed]
    expected = np.fromiter((fmpz(int(n)).is_prime() and fmpz(int(n)+DIAGONAL).is_prime()
                            for n in dual), bool)
    assert np.array_equal(combined, dual[expected])
    assert sha256(combined).hexdigest() == "cd6509955166a5d3d18f2e60cd3ee1719a90be27977ac627a2dff636ec89b714"
    assert result[2:10].tolist() == [1_960_409, 2_451_887, 1_959_697, 4_050_671,
                                     2675, 3314, 2637, 5593]
    print("Total, composite, prime, deeper losses, survivors",
          total, total-count, count, len(lost), count-len(lost))
    print("SHA-256 of prime labels lost, increasing u32le", sha256(lost).hexdigest())
    for delta, num, removed in zip((2, 2*WIDTH, WIDTH+1, WIDTH-1),
                                   result[2:6], result[6:10], strict=True):
        num = int(num)
        rate = len(lost)/count
        estimate = num*rate
        scale = sqrt(estimate*(1-rate)*(count-num)/(count-1))
        print("Spacing, selected, lost, reference, standardized difference", delta, num,
              int(removed), round(estimate, 3), round((int(removed)-estimate)/scale, 3))
    print("Diagonal product pairs, exclusions, remaining, SHA-256",
          int(result[5]), len(combined), int(result[5])-len(combined), sha256(combined).hexdigest())
    return count, lost, combined


def examples(h, hits, factors, lost):
    for delta in (2, 2*WIDTH, WIDTH+1, WIDTH-1):
        for label in lost:
            n = int(label)
            y, x = divmod(LAST-n, WIDTH)
            if x < 3 or x+3 >= WIDTH or y < 2 or not fmpz(n+delta).is_prime():
                continue
            k = np.searchsorted(hits, n+delta)
            if k < len(hits) and hits[k] == n+delta:
                continue
            q = int(factors[np.searchsorted(hits, n)])
            assert fmpz(q).is_prime()
            coefficient = int(h % q)*(pow(2, RECORD, q)-1)**2 % q
            assert (1+coefficient*(n*n-1)) % q == 0
            assert (1+coefficient*((n+delta)**2-1)) % q != 0
            print("Spacing, pair, x, y, divisor at first, C mod q",
                  delta, (n, n+delta), x, y, q, coefficient)
            break


def cost(survivors):
    # Descriptive model only. The sieve itself is exact.
    likelihood = 1.781072418*log(DEEP)/(100_000_000*log(10))
    trials = int(-log(2)/log1p(-likelihood))+1
    print("Local model probability, trials to median, expected primes",
          likelihood, trials, survivors*likelihood)
    assert trials == 5_105_094
    bits = 332_192_809
    all_pairs = trials*bits - 58*trials*(trials-1)//2
    squares = trials*bits - 13*28_191_098*29
    for width in (all_pairs, squares):
        writes = width*(BITS+RECORD-1)
        print("LCM lower bound in bits, years of generator writes at 320 GB/s",
              width, writes/(8*320e9*365.25*86400))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    start = cpu()
    size_and_powers()
    h = multiplier()
    residues = coefficients(h)
    hits, factors = extra_factors(residues, 0)
    pair_hits, pair_factors = extra_factors(residues, DIAGONAL)
    count, lost, combined = grid(hits, pair_hits)
    examples(h, hits, factors, lost)
    labels = combined[~np.isin(combined, lost) & ~np.isin(combined+DIAGONAL, lost)]
    for n in map(int, labels[:4]):
        q = int(pair_factors[np.searchsorted(pair_hits, n)])
        c = int(h % q)*(pow(2, RECORD, q)-1)**2 % q
        assert fmpz(q).is_prime() and (1+c*(n*(n+DIAGONAL)-1)) % q == 0
        print("Pair rejected only when combined", n, n+DIAGONAL, q, c)
    cost(count-len(lost))
    print("CPU seconds including the viewer", round(cpu()-start, 3))


if __name__ == "__main__":
    main()
