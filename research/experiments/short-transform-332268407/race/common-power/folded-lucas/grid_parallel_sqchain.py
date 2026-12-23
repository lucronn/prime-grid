"""Exact gap sieve and one joint Lucas chain for the 3-power strip."""
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
from statistics import median
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_parallel_sqfold import SPLIT, screen
from grid_record_ternary_witness import noncube, primary
from grid_strip_holdout import small_primes


EXPONENT = 109_051_904
TOTAL = 2*3**25
EDGE = 1_301_758
LIMIT = 4_000_000
OLD_DIGEST = "e45aed56e3d5df389f41c260e155b2d1e0393a2a52bba1653246530d4426361e"
GAP_DIGEST = "b72480a155e70bdd13b48d17a500072a4a001be9a5e539200d66a699686f8bbc"
MERGED_DIGEST = "df3586ed75b0ba0f80be775f3ea6c025200c09e846227d5542f5dd74b2b70aba"


def gap_primes(total, edge, cutoff):
    """Strip primes through sqrt(total) from total−h², 0<h<=edge."""
    assert isqrt(total) < cutoff and edge <= isqrt(total)
    remaining = memoryview(total-np.arange(edge+1,dtype=np.int64)**2)
    for p in small_primes(isqrt(total)):
        if total % p == 0:
            roots = (0,)
        elif p == 2:
            roots = (1,)
        elif fmpz(total).jacobi(p) == 1:
            r = int(fmpz(total%p).sqrtmod(p))
            roots = (r,p-r)
        else:
            continue
        for root in roots:
            for h in range(root or p,edge+1,p):
                value = remaining[h]//p
                while value%p == 0:
                    value //= p
                remaining[h] = value
    for h in range(1,edge+1):
        if remaining[h] > cutoff:
            yield h,remaining[h]


def progressions(total, exponent, edge, cutoff):
    """Each residue may hit even when its other root lies outside the strip."""
    assert 2*edge < cutoff
    for h,p in gap_primes(total,edge,cutoff):
        inverse = pow(3,-exponent,p)
        hits = []
        for signed in (h,-h):
            j = (signed-inverse)%p
            if j > edge:
                j -= p
            if -edge <= j <= edge and j%2 == 0:
                hits.append(j)
        if hits:
            assert fmpz(p).is_prime() and (total-h*h)%p == 0
            y = pow(3,exponent,p)
            assert all((total*y*y-(1+j*y)**2)%p == 0 for j in hits)
            yield p,hits


def screened_indices(verbose=False):
    positions = np.arange(-EDGE,EDGE+1,2,dtype=np.int64)
    old = screen(25,EXPONENT,positions,LIMIT)
    assert sha256(np.packbits(old,bitorder="little")).hexdigest() == OLD_DIGEST
    new = old.copy()
    shared = set()
    pairs = double = all_hits = active = 0
    examples = []
    for p,hits in progressions(TOTAL,EXPONENT,EDGE,LIMIT):
        live = [j for j in hits if old[(j+EDGE)//2]]
        pairs += len(hits)==2
        all_hits += len(hits)
        active += len(live)
        if len(live) == 2:
            double += 1
            shared.update(live)
        for j in live:
            if len(examples) < 5 or len(live)==2 and len(examples) < 10:
                examples.append((j,p))
            new[(j+EDGE)//2] = False
    if verbose:
        print("Incidences, double hits, survivor incidences, survivor pairs, vertices",
              all_hits,pairs,active,double,len(shared))
        print("Examples",examples)
        print("Before, after, digest",int(old.sum()),int(new.sum()),
              sha256(np.packbits(new,bitorder="little")).hexdigest())
    assert (all_hits,pairs,active,double,len(shared)) == (52079,12962,6003,177,354)
    assert sha256(np.packbits(new,bitorder="little")).hexdigest() == GAP_DIGEST
    return positions[new]


def extended_indices(verbose=False, include_wider=False):
    """Replay the d<=3 screen, optionally intersect with the full 80M sieve."""
    positions = np.arange(-EDGE,EDGE+1,2,dtype=np.int64)
    old = screen(25,EXPONENT,positions,LIMIT)
    assert sha256(np.packbits(old,bitorder="little")).hexdigest() == OLD_DIGEST
    with TemporaryDirectory() as directory:
        folder = Path(directory)
        executable = folder/"compare"
        raw = folder/"mask"
        output = folder/"hits"
        raw.write_bytes(old.astype(np.uint8).tobytes())
        run(["rtk","proxy","clang++","-O3","-std=c++17","-Wall","-Wextra",
             Path(__file__).with_suffix(".cpp"),"-o",executable],check=True)
        report = run(["rtk","proxy",executable,raw,output],stdout=PIPE,
                     text=True,check=True)
        records = [tuple(map(int,line.split())) for line in output.read_text().splitlines()]
    direct = old.copy()
    extended = old.copy()
    wider = old.copy()
    maximum = 0
    largest = None
    for j,p,rational in records:
        index = (j+EDGE)//2
        assert old[index] and j%2==0 and fmpz(p).is_prime() and p > LIMIT
        y = pow(3,EXPONENT,p)
        assert (TOTAL*y*y-(1+j*y)**2)%p==0
        if p <= 4*LIMIT:
            direct[index] = False
        if p <= 20*LIMIT:
            wider[index] = False
        if rational:
            extended[index] = False
        if p > maximum:
            maximum = p
            largest = j
    digest = sha256(np.packbits(extended,bitorder="little")).hexdigest()
    merged = wider & extended
    assert digest == "bf8a4eadb7e599c151e4acfa39d217dca98672e1f5692e7251367f3017f84f6c"
    assert sha256(np.packbits(merged,bitorder="little")).hexdigest() == MERGED_DIGEST
    assert (int(direct.sum()),int(extended.sum()),int(wider.sum()),int(merged.sum())) == (
        136630,128465,124468,123067)
    count,lo,hi = map(int, report.stdout.splitlines()[0].split()[1:])
    assert count == 4_385_681 and 1000*hi < 12*2**62
    low = (arb(lo)/2**62).exp()
    high = (arb(hi)/2**62).exp()
    if verbose:
        print(report.stdout.strip())
        print("Through 16M, rational, largest hit (index,p), digest",
              int(direct.sum()),int(extended.sum()),(largest,maximum),digest)
        print("Through 80M, merged, SHA256",int(wider.sum()),int(merged.sum()),
              sha256(np.packbits(merged,bitorder="little")).hexdigest())
        print("Large primes, modeled local multiplier",count,float(low),float(high))
        pixels = (-1301754,-1301748,1301722,-1301718,1301644,-1301586,1301562)
        print("Failures among the seven pixels",[(j,p) for j,p,_ in records if j in pixels])
    return positions[merged if include_wider else extended]


def trace(t, index, modulus):
    """D_index(t) by binary doubling."""
    if index == 0:
        return 2 % modulus
    u,v = t,(t*t-2)%modulus
    for bit in bin(index)[3:]:
        cross = (u*v-t)%modulus
        if bit == "0":
            u,v = (u*u-2)%modulus,cross
        else:
            u,v = cross,(v*v-2)%modulus
    return u


def checkpoints(t, exponent, modulus):
    """Traces at Y/3 and Y²/3, where Y=3**exponent."""
    for _ in range(exponent-1):
        t = t*((t*t-3)%modulus)%modulus
    x = t
    for _ in range(exponent):
        t = t*((t*t-3)%modulus)%modulus
    return x,t


def cubic_pair(c, u, modulus):
    return ((c+u)**2-c*u-3)%modulus


def each_factor(x, y, total, last, modulus):
    """D_(total−4i²)(y) and D_(4i)(x) use five products per step."""
    scale = trace(y,4,modulus)
    old_scale = scale
    step = (scale*scale-2)%modulus
    linear_step = trace(x,4,modulus)
    old_linear,linear = linear_step,2
    old_main = trace(y,total-4,modulus)
    main = trace(y,total,modulus)
    old_offset = trace(y,total+4,modulus)
    offset = trace(y,total+8,modulus)
    yield cubic_pair(main,linear,modulus)
    for _ in range(last):
        next_main = (scale*main-old_offset)%modulus
        next_offset = (scale*offset-step*old_offset+old_main)%modulus
        old_main,main = main,next_main
        old_offset,offset = offset,next_offset
        old_scale,scale = scale,(step*scale-old_scale)%modulus
        old_linear,linear = linear,(linear_step*linear-old_linear)%modulus
        yield cubic_pair(main,linear,modulus)


def seed(n):
    p = next(p for p in SPLIT if noncube(n,p))
    return fmpz(primary(p)[2]),fmpz(p)


def merge(rows):
    """Return the product and the two weighted sums without divisions."""
    if len(rows) == 1:
        return rows[0]
    mid = len(rows)//2
    m,x,z = merge(rows[:mid])
    n,y,w = merge(rows[mid:])
    return m*n, x*n+y*m, z*n+w*m


def combined(rows):
    modulus,top,bottom = merge(rows)
    while (shared := modulus.gcd(bottom)) > 1:
        modulus //= shared
    if modulus == 1:
        return modulus,fmpz(0)
    return modulus,top*pow(bottom,-1,modulus)%modulus


def joint(rows, total, exponent, last):
    modulus,t = combined(rows)
    if modulus == 1:
        return fmpz(1)
    x,y = checkpoints(t,exponent,modulus)
    product = fmpz(1)
    for value in each_factor(x,y,total,last,modulus):
        product = product*value%modulus
    return product.gcd(modulus)


def separate(data, total, exponent, use_checkpoints):
    product = fmpz(1)
    for j,n,t in data:
        if use_checkpoints:
            x,y = checkpoints(t,exponent,n)
            c = trace(y,total-j*j,n)
            u = trace(x,2*abs(j),n)
            passed = cubic_pair(c,u,n) == 0
        else:
            passed = trace(t,(n+1)//3,n) == n-1
        if passed:
            product *= n
    return product


def reduced():
    count = prime_count = combinations = mixed = 0
    for f in (3,5,7,9,11):
        total = 2*3**f
        last = isqrt(total)//2
        for exponent in (f+3,f+4,f+6):
            y = fmpz(3)**exponent
            assert y > 4*total
            rows = []
            data = []
            prime = []
            for j in range(-2*last,2*last+1,2):
                n = total*y*y-(1+y*j)**2
                top,bottom = seed(n)
                rows.append((n,top,bottom))
                t = top*pow(bottom,-1,n)%n
                data.append((j,n,t))
                good = bool(n.is_prime())
                prime.append(n if good else 1)
                prime_count += good
                count += 1
            target = prod(prime)
            assert separate(data,total,exponent,False) == target
            assert separate(data,total,exponent,True) == target
            # Extra joint factors corresponding to omitted labels are intentional.
            for stride in (1,3,7):
                selection = rows[::stride]
                modulus,t = combined(selection)
                mixed += modulus < prod(n for n,_,_ in selection)
                assert joint(selection,total,exponent,last) == prod(prime[::stride])
                combinations += 1
            # Check each factor directly over a separate composite modulus.
            modulus = fmpz(5**3*7**2*17)
            t = (f+exponent)%modulus
            x,h = checkpoints(t,exponent,modulus)
            for i,value in enumerate(each_factor(x,h,total,last,modulus)):
                k = (total-4*i*i)*y*y//3
                l = 4*i*y//3
                actual = (trace(t,k+l,modulus)+1)*(trace(t,k-l,modulus)+1)
                assert value == actual%modulus
    print("Individual labels, primes, joint tests, noncoprime batches",
          count,prime_count,combinations,mixed)


def times():
    total = 2*3**5
    for exponent in (48,192,576):
        y = fmpz(3)**exponent
        data,rows = [],[]
        for j in range(-6,8,2):
            n = total*y*y-(1+y*j)**2
            top,bottom = seed(n)
            rows.append((n,top,bottom))
            data.append((j,n,top*pow(bottom,-1,n)%n))
        samples = [[],[],[]]
        outcomes = []
        for rotation in range(3):
            for i in range(3):
                method = (rotation+i)%3
                start = process_time()
                if method == 2:
                    value = joint(rows,total,exponent,3)
                else:
                    value = separate(data,total,exponent,method==1)
                samples[method].append(1000*(process_time()-start))
                outcomes.append(value)
        assert len(set(outcomes)) == 1
        print("Bits, CPU ms for seven labels binary, checkpoints, joint",
              int(data[0][1].bit_length()),*[round(median(t),3) for t in samples])


def width(positions):
    low = 2*EXPONENT*arb(3).log()+arb(TOTAL-EDGE**2-1).log()
    high = 2*EXPONENT*arb(3).log()+arb(TOTAL).log()
    assert low/arb(2).log() > 345_686_378 and high/arb(2).log() < 345_686_398
    assert len(positions) == 123067 and len(set(abs(positions))) == 116414
    size = len(positions)*345_686_378/8
    writes = size*(2*EXPONENT-1)
    print("Survivor decimal TB and write-only device years at 320 GB/s",
          size/1e12,writes/320e9/(365*86400))
    initial = 2*(2*EXPONENT-1)
    assert initial == 436_207_614
    print("Tripling products, safe joint ceiling",initial,initial+8*(EDGE//2+1)+400)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.prec = 128
    ctx.threads = 1
    begin = process_time()
    reduced()
    times()
    pairwise = screened_indices(True)
    covered = extended_indices(True,include_wider=True)
    assert np.isin(covered,pairwise).all()
    width(covered)
    print("CPU seconds",round(process_time()-begin,4))
