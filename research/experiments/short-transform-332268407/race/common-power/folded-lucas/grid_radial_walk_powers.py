"""Compare sharing two powers at a common modulus and at distinct grid labels."""
from math import gcd, lcm, prod
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_radial_step import FILE, SIZE, check
from grid_radial_subset import certify, signed
from grid_radial_walk import combine


def shared_powers(base, wheel, shared, modulus, targets):
    value = pow(fmpz(base),wheel,modulus)
    x = pow(value,shared.start,modulus)
    y = pow(value,shared.span,modulus)
    results = []
    for (h,d),part in zip(shared.corrections,targets,strict=True):
        large = (x%part)*pow(y%part,h,part)%part
        results.append(large*pow(value%part,d,part)%part)
    return results


def final_products(v, q, r, part):
    x = pow(v,q//r,part)
    y = pow(x,r,part)
    return (y-1).gcd(part)//(x-1).gcd(part), (y+1).gcd(part)//(x+1).gcd(part)


def timed(function, repeats=3):
    durations = []
    for _ in range(repeats):
        start = process_time()
        values = function()
        durations.append(process_time()-start)
    return values,median(durations)*1000


def compare(factors, width, bits, scales, count):
    q,r = prod(factors),factors[0]
    wheel = lcm(*scales)
    step = 105
    rng = Random(231+bits)
    length = fmpz(1)<<bits
    offsets = [rng.randrange(step) for _ in range(count)]
    moves = [(v,rng.randrange(v)) for v in rng.choices([11,13,17,19],k=count-1)]
    shared = combine(1<<width,step,length,offsets,fmpz(rng.getrandbits(bits)),moves)
    assert shared.start>0 and gcd(shared.scale*wheel,q)==1
    ks = [shared.multiplier(i) for i in range(count)]
    labels = [[1+2*q*a*k for a in scales] for k in ks]
    assert max(map(max,labels)) < q**3
    targets = [prod(row) for row in labels]
    full = prod(targets)
    base = 2

    def split_rows():
        return [signed(row,q,r,k,wheel,base) for k,row in zip(ks,labels,strict=True)]

    def two_powers():
        residues = shared_powers(base,wheel,shared,full,targets)
        return [(*final_products(v,q,r,m),v) for v,m in zip(residues,targets,strict=True)]

    direct,split_time = timed(split_rows)
    grouped,group_time = timed(two_powers)
    selected = successes = missed = primes = 0
    for row,m,original,result in zip(labels,targets,direct,grouped,strict=True):
        pos,neg,v = result
        assert pow(original[2],shared.scale,m)==v
        for n in row:
            # V may change contributions from composites. Prime-label signs agree.
            chosen = (pos*neg)%n==0
            proven = chosen and certify(int(n),factors,v)
            if n.bit_length()<=64:
                prime = bool(n.is_prime())
            else:
                # The large test case uses only decisive witnesses.
                prime = pow(fmpz(2),n-1,n)==1
                assert not prime or proven
            assert not proven or prime
            if prime:
                assert ((pos%n==0),(neg%n==0))==((original[0]%n==0),(original[1]%n==0))
                assert certify(int(n),factors,original[2]) == proven
            selected += chosen
            successes += proven
            missed += prime and not proven
            primes += prime

    # One auxiliary modulus for every exponent isolates the effect of width.
    aux = (fmpz(1)<<1279)-1
    same,common_time = timed(lambda: shared_powers(base,wheel,shared,aux,[aux]*count))
    naive,naive_time = timed(lambda: [pow(fmpz(base),k*wheel*shared.scale,aux) for k in ks])
    assert naive==same
    print("Rows, labels, total bits, A and span bits",
          count,count*len(scales),full.bit_length(),shared.start.bit_length(),shared.span.bit_length())
    print("Primes, selected, proven, missed",primes,selected,successes,missed)
    print("Separate and shared ms, actual label products",split_time,group_time)
    print("Separate and shared ms, same auxiliary modulus",naive_time,common_time)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    compare([859,919],24,17,range(1,13),62)
    factors = []
    with FILE.open("rb") as stream:
        for _ in range(2):
            record = stream.read(SIZE)
            seed = int.from_bytes(record[1:5],"big")
            assert fmpz(seed).is_prime()
            factors.append(int(check(record,{seed})))
    compare(factors,1850,1840,[1],8)
