"""Exhaust direct prime-field splitting for high-degree reciprocal trinomials."""

from array import array
from collections import Counter, defaultdict
from math import prod
from flint import arb, ctx, fmpz, nmod_poly
import numpy as np


D0 = 1 << 23
SIGNED = 1 << 31


def traces(d, p):
    """List the negative traces of non-self-inverse d-th powers once each."""
    if (p-1)%d:
        return set()
    k = (p-1)//d
    if k <= 2:
        return set()
    divisors = [int(q) for q, _ in fmpz(k).factor()]
    for base in range(2,p):
        r = pow(base,d,p)
        if all(pow(r,k//q,p)!=1 for q in divisors):
            break
    else:
        raise AssertionError("missing subgroup generator")
    assert pow(r,k,p)==1
    step = (r+pow(r,-1,p))%p
    previous, current = 2, step
    result = set()
    for _ in range((k-1)//2):
        result.add(-current%p)
        previous, current = current, (step*current-previous)%p
    assert len(result)==(k-1)//2 and not result.intersection((2,p-2))
    return result


def lifts(residue, p, half):
    start = -half + (residue+half)%p
    return range(start,half,p)


def controls():
    comparisons = expansions = signed = 0
    for p in range(2,128):
        if not fmpz(p).is_prime():
            continue
        for d in (2,4,8,16,32):
            expected = traces(d,p)
            for a in range(p):
                count = sum((pow(x,2*d,p)+a*pow(x,d,p)+1)%p==0 for x in range(p))
                assert (count==2*d)==(a in expected)
                comparisons += 1
            for half in (8,64,128):
                actual = sorted(x for t in expected for x in lifts(t,p,half))
                assert actual==[x for x in range(-half,half) if x%p in expected]
                signed += 1
    for d in (2,4,8,16,32,64):
        for a in range(-15,16):
            square = [0]*(4*d-1)
            for i in range(d+1,2*d):
                for j in range(d+1,2*d):
                    square[i+j] += 1
            for i in reversed(range(2*d,len(square))):
                square[i-d] -= a*square[i]
                square[i-2*d] -= square[i]
                square[i] = 0
            assert square[d]==(d-1)*(a*a-1)
            expansions += 1
    print("Root counts, signed lift panels, reduced squares",comparisons,signed,expansions)


def census():
    fields = defaultdict(list)
    primes = rows = 0
    for k in range(1,512):
        p = 1+k*D0
        if not fmpz(p).is_prime():
            continue
        primes += 1
        residues = traces(D0,p)
        rows += len(residues)
        for a in residues:
            for coefficient in lifts(a,p,SIGNED):
                fields[coefficient].append(p)
    print("Primes, traces, signed incidences, coefficients",primes,rows,
          sum(map(len,fields.values())),len(fields))
    print("Field counts",sorted(Counter(map(len,fields.values())).items()))
    passed = []
    for a, moduli in fields.items():
        assert len(moduli)==len(set(moduli)) and -SIGNED<=a<SIGNED
        if 2*(D0-1)*abs(a*a-1)<prod(moduli):
            passed.append(a)
    print("Survivors with number of fields",[(a,len(fields[a])) for a in sorted(passed)])
    print("Other repeated lifts",sorted((a,len(v)) for a,v in fields.items()
                                       if len(v)>1 and a not in passed)[:10])
    assert min(abs(a) for a,v in fields.items() if len(v)==1)==226_311
    exceptional = -1_509_949_443
    assert exceptional**2-1==8*prod(fields[exceptional])
    return set(passed)


def power_image(d, p):
    """Build the entire image from products, without using the trace recurrence."""
    size = (p-1)//d
    image = {1}
    for base in range(2,p):
        root = pow(base,d,p)
        if root not in image:
            previous = tuple(image)
            current = root
            while current not in image:
                image.update(current*x%p for x in previous)
                current = current*root%p
        if len(image)==size:
            return image
    raise AssertionError("incomplete power image")


def leading_coefficients(image, b, p):
    for root, inverse in image.items():
        other = b*inverse%p
        if root<other:
            yield -(root+other)%p


def required_product(d, a, b):
    return 2*(d-1)*max(abs(a),abs(b),abs(a*b),abs(a*a-b))


def all_constants():
    possible = defaultdict(list)
    images = {}
    for k in range(2,512):
        p = 1+k*D0
        if fmpz(p).is_prime():
            images[p] = {x: pow(x,-1,p) for x in power_image(D0,p)}
            for residue in images[p]:
                for b in lifts(residue,p,SIGNED):
                    possible[b].append(p)
    counts = Counter(map(len,possible.values()))
    print("Possible constants, signed incidences and histogram",
          len(possible),sum(map(len,possible.values())),sorted(counts.items()))
    survivors = set()
    for b, moduli in sorted(possible.items()):
        # This upper product gives away every field containing the constant term.
        if 2*(D0-1)*abs(b)>=prod(moduli):
            continue
        candidates = defaultdict(list)
        for p in moduli:
            for residue in leading_coefficients(images[p],b,p):
                for a in lifts(residue,p,SIGNED):
                    candidates[a].append(p)
        keep = []
        for a, fields in candidates.items():
            assert len(fields)==len(set(fields))
            if required_product(D0,a,b)<prod(fields):
                survivors.add((a,b))
                keep.append((a,len(fields)))
        print("B, possible fields, distinct A, passing A and field count",
              b,len(moduli),len(candidates),sorted(keep))
    return survivors


def check_constants():
    tests = divisions = 0
    for d in (2,4,8):
        for p in range(3,90,2):
            if (p-1)%d or not fmpz(p).is_prime():
                continue
            image = {x: pow(x,-1,p) for x in power_image(d,p)}
            from_pairs = {(a,b) for b in image for a in leading_coefficients(image,b,p)}
            powers = [pow(x,d,p) for x in range(p)]
            for a in range(p):
                hits = Counter(-(v+a)*v%p for v in powers)
                assert {b for b in hits if hits[b]==2*d}=={b for t,b in from_pairs if t==a}
                tests += p
    for d in (2,4,8,16,32):
        for a in range(-4,5):
            for b in range(-4,5):
                observed = []
                for first in (d//2+1,d+1):
                    square = [0]*(4*d-1)
                    for i in range(first,first+d-1):
                        for j in range(first,first+d-1):
                            square[i+j] += 1
                    for i in reversed(range(2*d,len(square))):
                        square[i-d] -= a*square[i]
                        square[i-2*d] -= b*square[i]
                    observed.extend((square[0],square[d]))
                    divisions += 1
                assert observed==[(d-1)*v for v in (-b,-a,a*b,a*a-b)]
                assert required_product(d,a,b)==2*max(map(abs,observed))
    print("Two-parameter root panels and reductions",tests,divisions)


def rank_checks():
    cases = nonsplit = tight = 0
    example = None
    for p in range(3,50,2):
        if not fmpz(p).is_prime():
            continue
        for d in (2,4,8,16):
            gap = [0]*(d-1)
            for a in range(p):
                for b in range(p):
                    f = nmod_poly([b,*gap,a,*gap,1],p)
                    _, factors = f.factor()
                    cases += 1
                    t = len(factors)
                    if t==2*d:
                        continue
                    nonsplit += 1
                    assert 2*t<=3*d
                    if 2*t==3*d:
                        tight += 1
                        if d==16 and b and example is None:
                            example = p,d,a,b
    print("Rank checks, nonsplit, tight t, example",cases,nonsplit,tight,example)


def three_fields(d, b=None):
    """Generate each signed lift at most once per field, then find triple runs."""
    entries = array("i")
    for k in range(2,(1 << 32)//d):
        p = 1+k*d
        if not fmpz(p).is_prime() or (b is not None and pow(b,k,p)!=1):
            continue
        image = power_image(d,p)
        if b is None:
            residues = image
        else:
            inverse = {x: pow(x,-1,p) for x in image}
            residues = leading_coefficients(inverse,b,p)
        for residue in residues:
            entries.extend(lifts(residue,p,SIGNED))
    assert entries.itemsize==4
    values = np.frombuffer(entries,dtype=np.int32)
    values.sort()
    triples = np.unique(values[2:][values[2:]==values[:-2]])
    print("Constant, incidences, triple count and first ten",b,len(entries),
          len(triples),triples[:10].tolist())
    return triples.tolist()


def current_length():
    d = 1 << 20
    pairs = {(a,b) for b in three_fields(d) for a in three_fields(d,b)}
    print("Current-length pairs with at least three fields",sorted(pairs))
    return pairs


def physical_window(a):
    """Bracket the effect of the two lower terms on the logarithm."""
    correction = arb(2)**(-D0+32)
    assert correction<arb("1e-50") and abs(a)<=SIGNED
    lower, upper = arb(10).log()*99_999_999, arb(2).log()*340_000_000
    first = int((lower/(2*D0)).exp().ceil().unique_fmpz())
    last = int((upper/(2*D0)).exp().floor().unique_fmpz())
    for x, sign, edge in ((first-1,-1,lower),(first,1,lower),(last,-1,upper),(last+1,1,upper)):
        assert sign*(2*D0*arb(x).log()-edge)>2*correction
    count = last-first+1 if a%2 else last//2-(first-1)//2
    print("A, first, last, odd outputs",a,first,last,count)
    return count


def main():
    controls()
    passed = census()
    if passed!={-1,0,1}:
        raise SystemExit("unexpected signed coefficients require separate analysis")
    check_constants()
    pairs = all_constants()
    assert pairs=={(-1,1),(0,1),(1,1),(0,-1)}, sorted(pairs)
    rank_checks()
    assert current_length()==pairs
    with ctx.workprec(192):
        count = physical_window(-1)+physical_window(0)
        maximum = count+2*173_763
        depth = 44+arb(117_429_180_625).log()/arb(2).log()
        probability = arb("1.781072417990198")*depth/333_192_839
        print("Counts, trinomials and union cap",count,maximum)
        for n in (count,maximum):
            chance = 1-(1-probability)**n
            ratio = (1-(-arb(2).log()/n).exp())/probability
            print(n,"nominal gross %, half-odds multiplier",(100*chance).str(14),ratio.str(14))
            assert chance<arb(".5")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the arithmetic checks")
    main()
