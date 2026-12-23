"""Turn one folded-square distribution into a suffix parity oracle for a Riesel block."""
from bisect import bisect_right
from collections import Counter
from math import factorial, lcm, prod
import json
import sys

from flint import arb, ctx, fmpz

from check import HERE, check, factors

M = 332_192_808
K = 30
WIDTH = 1 << 27


def number(m, k, j):
    return ((2**k+1+6*j) << m)-1


def aggregate(numbers):
    divisor = factorial(len(numbers))
    for q in (2,3):
        while divisor % q == 0:
            divisor //= q
    value, remainder = divmod(prod(numbers),divisor)
    check(remainder == 0 and lcm(*numbers) % value == 0, "factorial stripping")
    return value


def lucas(n):
    # (V_s,V_{s+1}) -> (V_{2s}, V_{2s+1}) or (V_{2s+1}, V_{2s+2}).
    a, b = 2, 4
    for bit in bin((n+1)//4)[2:]:
        middle = (a*b-4) % n
        if bit == "0":
            a,b = (a*a-2) % n, middle
        else:
            a,b = middle, (b*b-2) % n
    return a == 0


def group_sizes(count):
    check(count >= 2 and not count & (count-1), "use a power of two")
    if count == 2:
        return [1,1]
    quarter = count//4
    tail = [1 << i for i in reversed(range(quarter.bit_length()-1))]
    return [quarter+1,quarter,quarter,*tail]


def locate(count, suffix):
    # Probe groups from right to left. An odd suffix isolates an odd
    # group because all the previously tested groups were even.
    end = count
    for width in group_sizes(count):
        start = end-width
        if suffix(start):
            break
        end = start
    else:
        return None
    # The suffix at end is always even.
    while end-start > 1:
        mid = (start+end)//2
        if suffix(mid):
            start = mid
        else:
            end = mid
    return start


def direct_queries(numbers, modulus):
    # Evaluate at all thresholds simultaneously with an ordinary integer scan.
    # For a given nonzero distance d all cutoffs n_j <= floor(M/d) accept it.
    # XOR difference array for the prefixes [0,stop).
    toggles = [0]*(len(numbers)+1)
    limit = modulus // numbers[0]
    for i in range(1,modulus//2+1):
        r = i*i % modulus
        d = min(r,modulus-r)
        if 0 < d <= limit:
            stop = bisect_right(numbers,modulus//d)
            toggles[0] ^= 1
            toggles[stop] ^= 1
    answer = []
    value = 0
    for bit in toggles[:-1]:
        value ^= bit
        answer.append(value)
    return answer


def control_intervals():
    stats = Counter()
    for m in (4,6,8,10):
        k = m-2
        numbers = [number(m,k,j) for j in range((2**k+4)//6)]
        actual = [bool(fmpz(n).is_prime()) for n in numbers]
        stats["inputs"] += len(numbers)
        stats["primes"] += sum(actual)
        check([lucas(n) for n in numbers] == actual, "wrong Lucas verdict")
        for i in range(len(numbers)):
            for stop in range(i+1,len(numbers)+1):
                block = numbers[i:stop]
                modulus = aggregate(block)
                stats["blocks"] += 1
                stats["stripped"] += len(block) >= 5
                # The factor formula checks every suffix in a fixed aggregate.
                powers = [q**a for q,e in factors(modulus) if q%4 == 3 for a in range(1,e+1)]
                response = [sum(d//cutoff for d in powers)%2 for cutoff in block]
                expected = [sum(actual[j:stop])%2 for j in range(i,stop)]
                check(response == expected, "wrong suffix")
                stats["suffixes"] += len(block)
                if modulus < 3_000_000:
                    check(direct_queries(block,modulus) == expected, "direct square mismatch")
                    stats["direct"] += 1
    return dict(stats)


def direct_examples():
    result = []
    for numbers in ([35,39,43,47], [35,39,51,59], [35,39,43,51], [35,39,51,55]):
        modulus = lcm(*numbers)
        response = direct_queries(numbers,modulus)
        index = locate(len(numbers),response.__getitem__)
        hits = [j for j,n in enumerate(numbers) if fmpz(n).is_prime()]
        check(response == [sum(j>=i for j in hits)%2 for i in range(len(numbers))],
              "incorrect LCM response")
        check(index in hits if index is not None else all(response[j]==0 for j in (0,1,2)),
              "wrong index")
        result.append(dict(numbers=numbers,modulus=modulus,suffixes=response,selected=index))
    return result


def selection():
    stats = Counter()
    for bits in range(1,5):
        count = 1 << bits
        boundaries = []
        start = count
        for width in group_sizes(count):
            start -= width
            boundaries.append(start)
        check(start == 0, "incomplete partition")
        for mask in range(1 << count):
            probes = []
            def suffix(start):
                probes.append(start)
                return (mask >> start).bit_count()%2
            index = locate(count,suffix)
            stats["tested_patterns"] += 1
            stats["max_probes"] = max(stats["max_probes"],len(probes))
            check(len(probes) <= bits+1, "excess probes")
            if index is not None:
                check((mask >> index)&1, "selected a composite")
                stats["located"] += 1
            else:
                check(all((mask >> j).bit_count()%2==0 for j in boundaries),
                      "missed odd group")
                stats["missed_nonempty"] += bool(mask)
    return dict(stats)


def target():
    ctx.prec = 192
    h = M+K
    check(M%2 == K%2 == 0 and (1 << K)%6 == 4, "wrong residues")
    check((1 << K)+1+6*(WIDTH-1) < 1 << (K+1) and M>K+3, "wrong size")
    ln2 = arb(2).log()
    digit_bounds = []
    probabilities = []
    two_halves = []
    groups = group_sizes(WIDTH)
    check(sum(groups)==WIDTH and len(groups)==28, "group sizes")
    for index,size in enumerate(groups,1):
        check(size <= 1 << (28-index), "insufficient bisection budget")
    for bits in (h,h+1):
        digits = int((bits*ln2/arb(10).log()).floor().unique_fmpz())+1
        digit_bounds.append(digits)
        # Heuristic prime density conditional on being coprime to six.
        prob = 3/(bits*ln2)
        odd = (1-(1-2*prob)**(WIDTH//2))/2
        two_halves.append(1-(1-odd)**2)
        miss = prod((1+(1-2*prob)**size)/2 for size in groups)
        probabilities.append(1-miss)
    check(min(digit_bounds) >= 100_000_000, "wrong digit count")
    low,high = min(probabilities), max(probabilities)
    check(low > arb("0.76284") and high < arb("0.76285"), "model changed")
    check(min(two_halves)>arb("0.65543") and max(two_halves)<arb("0.65544"), "old model")
    # The stripped factorial is less than L^L.
    low_bits = (h-27)*WIDTH
    high_bits = (h+1)*WIDTH
    return dict(exponent=M,index_bits=K,count=WIDTH,threshold_bits=h,
                digit_bounds=digit_bounds,aggregate_bits_between=[low_bits,high_bits],
                minimum_bytes=low_bits//8,maximum_probes=28,
                modeled_probability_millionths=[int((low*10**6).floor().unique_fmpz()),
                                                int((high*10**6).ceil().unique_fmpz())],
                seconds_per_probe_upper=365*86400//28)


if __name__ == "__main__":
    data = dict(controls=control_intervals(),examples=direct_examples(),
                selection=selection(),target=target())
    path = HERE/"batch.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(data,stream,indent=2)
            stream.write("\n")
    check(json.loads(path.read_bytes())==data, "changed batch")
    print(data)
