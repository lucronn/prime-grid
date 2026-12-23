"""Exact row parity by Eisenstein sums, cyclic convolution and independent rank checks."""
from itertools import product
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly
from grid_parallel_squnit import EXACT_LEVEL, fold_divisors, level_of, literal


def positions(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length()-1
        mask ^= low


def bits(entries):
    return sum(int(value) << i for i,value in enumerate(entries))


def pivot_add(basis, column, witness=0):
    while column:
        i = column.bit_length()-1
        if i not in basis:
            basis[i] = (column,witness)
            return True,witness
        row,word = basis[i]
        column ^= row
        witness ^= word
    return False,witness


def table(h):
    """Each column is one geometric progression with an odd length."""
    q = 3**h
    logs = {}
    columns = []
    pivots = {}
    for i in range(q//3):
        d = pow(4,i,q)
        logs[d] = i
        odd = d if d%2 else d+q
        column = 0
        for step in range(pow(odd,-1,2*q)):
            column ^= 1 << (d*step%q)
        assert pivot_add(pivots,column,1 << i)[0]
        columns.append(column)
    assert len(logs) == len(pivots) == q//3
    return logs,columns,pivots


def decode(code, columns):
    out = 0
    for i in positions(code):
        out ^= columns[i]
    return out


def recover(vector, pivots):
    new,word = pivot_add(pivots,vector)
    assert not new
    return word


def combine(codes, length):
    """Binary cyclic convolution in the logarithm of the residue."""
    result = 1
    for code in codes:
        raw = 0
        for i in positions(code):
            raw ^= result << i
        result = (raw & ((1 << length)-1)) ^ (raw >> length)
    return result


def norm_divisors(X,z,n):
    out = []
    for b in range(1,isqrt(n//3)+1):
        square = n-3*b*b
        a = isqrt(square)
        if a*a == square:
            out.extend((gcd(n,z*a-X*b),gcd(n,z*a+X*b)))
    assert len(out) == len(set(out))
    return sorted(out)


def ordinary_divisors(n):
    lo = [d for d in range(1,isqrt(n)+1) if n%d == 0]
    return lo+[n//d for d in reversed(lo)]


def encode(n,divisors,logs,unitary=False):
    q = 3*len(logs)
    code = 0
    for d in divisors:
        if unitary:
            keep = gcd(d,n//d) == 1
        else:
            keep = all(d%(t*t) for t in divisors if 1<t and t*t<=d)
        if keep:
            code ^= 1 << logs[d%q]
    return code


def label(h,u,v):
    q = 3**h
    X,z = u*q-2,v*q
    n = (X*X+3*z*z)//4
    assert (u*u+3*v*v)//4+u+1 < q and gcd(X,z) == 1
    return X,z,n


def orbit_check(h,vector,primes):
    """Build the actual primitive field and rank the T-conjugates over F_2."""
    q = 3**h
    length = q//3
    x = nmod_poly([0,1],2)
    modulus = x**(2*length)+x**length+1
    s = nmod_poly([(vector >> i)&1 for i in range(q)],2)%modulus
    w = nmod_poly([i%2 for i in range(q)],2)
    assert ((1+x)*w)%modulus == 1
    normalized = (s*w)%modulus
    largest = max(map(level_of,primes))
    if largest >= h:
        assert vector == 0
        return 0
    assert s and normalized
    current = s
    for i in range(1,2*length+1):
        current = (current*current)%modulus
        assert (current == s) == (i == 2*length)
    pivots = {}
    current = normalized
    for i in range(length):
        pivot_add(pivots,bits(current.coeffs()))
        current = (current**4)%modulus
        assert (current == normalized) == (i == length-1)
    assert len(pivots) == length-3**(largest-1)
    return len(pivots)


def reference(batch,h):
    primes = [int(p) for _,_,n in batch for p,_ in fmpz(n).factor()]
    assert len(set(primes)) == len(primes)
    total = prod(n for _,_,n in batch)
    vector = bits(fold_divisors(total,h,primes))
    assert (not vector) == any(fmpz(n).is_prime() for _,_,n in batch)
    return vector,primes


def check():
    tested = repeated = alias = direct = 0
    for h in range(2,6):
        q = 3**h
        logs,columns,pivots = table(h)
        for u,v in product(range(1,18,2),repeat=2):
            if (u*u+3*v*v)//4+u+1 >= q or gcd(u*q-2,v) != 1:
                continue
            item = X,z,n = label(h,u,v)
            divisors = norm_divisors(X,z,n)
            assert divisors == ordinary_divisors(n)
            expected,primes = reference([item],h)
            code = encode(n,divisors,logs)
            primitive = encode(n,divisors,logs,True)
            assert recover(expected,pivots) == code
            assert decode(code,columns) == expected
            assert bool(code) == bool(primitive)
            if n <= 200_000:
                assert bits(literal(n,h)) == expected
                direct += 1
            if prod(primes) != n:
                repeated += 1
            else:
                assert primitive == code
            alias += primitive != code
            orbit_check(h,expected,primes)
            tested += 1
    print("Labels, repeated, differing unitary codes, direct unit checks",
          tested,repeated,alias,direct)


def batch_code(batch,logs,columns,use_circle):
    codes = []
    for X,z,n in batch:
        divisors = norm_divisors(X,z,n) if use_circle else ordinary_divisors(n)
        codes.append(encode(n,divisors,logs))
    return decode(combine(codes,len(columns)),columns)


def examples():
    cases = [(3,[(1,1),(3,1)]), (3,[(1,1),(1,3)]),
             (5,[(9,v) for v in (3,7,9,11,13)]),
             (5,[(9,v) for v in (1,3,7,9,11,13)])]
    for h,addresses in cases:
        start = process_time()
        logs,columns,pivots = table(h)
        setup = process_time()-start
        batch = [label(h,u,v) for u,v in addresses]
        total = prod(n for _,_,n in batch)
        costs = []
        expected,primes = reference(batch,h)
        rank = orbit_check(h,expected,primes)
        for circle in (True,False):
            start = process_time()
            for _ in range(5):
                assert batch_code(batch,logs,columns,circle) == expected
            costs.append(round((process_time()-start)*200,4))
        if total < 5_000_000:
            start = process_time()
            assert bits(literal(total,h)) == expected
            costs.append(round((process_time()-start)*1000,4))
            children = [recover(bits(literal(n,h)),pivots) for _,_,n in batch]
            assert decode(combine(children,len(columns)),columns) == expected
        print("P, weight, rank, setup ms, circle/divisor/unit ms", total,
              expected.bit_count(),rank,round(setup*1000,4),costs)


def full_bounds():
    qbits = EXACT_LEVEL*arb(3).log()/arb(2).log()
    rank_bits = qbits+1-2*arb(3).log()/arb(2).log()
    assert rank_bits > 99657859
    assert (332192814-arb(3).log()/arb(2).log())/2 > 166096406
    print("log2(minimum nonzero conjugate rank)",rank_bits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.prec = 112
    ctx.threads = 1
    started = process_time()
    check()
    examples()
    full_bounds()
    print("CPU seconds",round(process_time()-started,4))
