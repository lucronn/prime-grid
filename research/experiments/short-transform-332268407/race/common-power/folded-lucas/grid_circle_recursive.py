"""Numerical bounds and a full 1,333-position trial of the recursive grid."""
from hashlib import sha256
from json import dumps, loads
from math import gcd, isqrt
from pathlib import Path
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_circle_certified import ANCHOR, BASE, N, SIZE, discriminant_allows_prime
from grid_circle_cyclic import GEN, GROUPS, ORDER, Q, RESIDUE, buckets, packed, read

CERTIFICATE = Path(__file__).with_name("grid_circle_recursive.json")
BITS = [N]
while BITS[-1] > 1876:
    BITS.append(BITS[-1]//3+1)


def bounds():
    """Verify the recursive proof constants without evaluating any giant powers."""
    two = arb(2)
    log2 = two.log()
    assert len(BITS) == 12 and BITS[11] == 1876
    assert arb("0.99")*2**12 > 1877*log2
    assert 1877*log2 / arb("1.98") < 660
    assert 1-96/(840*1876*log2) > arb("0.99")
    assert 2*64*4*120*2**25/(1-two**-31) < 2**44
    worst_extra = 0
    worst_success = 1
    for j, (bits, child) in enumerate(zip(BITS[:-1], BITS[1:], strict=True)):
        top = j == 0
        m = BASE if top else Q
        size = SIZE if top else bits//128
        length = GROUPS*size
        phi = int(fmpz(m).euler_phi())
        assert 3*child >= bits+1 and 100*(child+1) < 35*bits
        assert 16*size < ORDER and (top or length < 2**25)
        step_bits = child+1+m.bit_length()
        assert step_bits+2*length+(length-1).bit_length()+1 <= bits-512
        assert bits+1 < 2*(bits-step_bits-1-510)

        ell = 2+(bits+2)*log2
        h = int(ell.floor().unique_fmpz()).bit_length()
        assert 2**(h-1) < ell < 2**h
        atom = 12+44*(10-j)
        overhead = 19 if top else 0
        assert m <= 120*(1 << overhead)
        assert 2*child*24 <= 19*bits and child*24 >= bits and child*24 <= 11*bits
        discrepancy = atom+(phi-1).bit_length()+12+overhead+6*h+2-bits//24
        assert discrepancy <= (-225 if top else -129)
        assert (phi-1).bit_length()+h-arb("0.65")*bits < -3000

        cutoff = 60 if top else 32
        error_bits = 164 if top else 96
        lower = (bits-2*cutoff-1)*log2
        upper = (bits+1)*log2
        assert lower > (arb("0.03")*arb(m).sqrt()*arb(m).log()**3 if top else arb(8*10**9).log())
        assert 2*two**(2*cutoff-error_bits)/(1-two**-512) < two**(2*cutoff-error_bits+2)
        delta = arb("3.01")*phi/((160 if top else 840)*lower)+two**(2*cutoff-error_bits+2)
        a = (arb(m)/phi)*(1-delta)/upper
        b = (arb(m)/phi)*(1+delta)*(1+two**-490)/lower
        series = arb.pi()**2/6
        for p in (2, 3, 5, 7, 11, 13, 17, 19):
            if m % p == 0:
                series *= 1-1/arb(p*p)
        f = b*(series-1)+two**(-cutoff)+two**-510
        success = (1-two**(-child))*(3*length*a-length*(length+2*size-3)*b*(b+f))/4
        print(j, bits, child, size, discrepancy, round(float(success), 9))
        if top:
            assert (1-two**-60)*success > arb("0.50402049")
        else:
            worst_success = min(worst_success, success)
            worst_extra = max(worst_extra, length*f)
    assert worst_success > arb("0.49097") and worst_extra < arb("0.076")
    epsilon = two**-31
    assert two**-32+arb("0.51")**64 < epsilon
    attempts = arb("2.041")
    assert (1/arb("0.49")+64*two**-32)/(1-epsilon) < attempts
    invocations = (1-epsilon)**-10
    assert 2*(1+10*attempts*invocations) < arb("42.83")
    assert 10*attempts*invocations < arb("20.42")
    witness_count = 1+attempts*(two**-1876+arb("0.076"))+64*two**-32/(1-epsilon)
    assert witness_count < arb("1.156")
    subtotal = sum(BITS[1:-1])
    assert N+invocations*attempts*subtotal < 671_189_852
    assert N+invocations*arb("1.156")*subtotal < 524_197_014
    assert N+subtotal == 498_286_411
    print("Squaring bounds, successful chain and replay of stored residues",
          N+subtotal, sum(BITS[1:]))


def fixed_grid():
    """Reproduce the seed and the first parent progression using integer arithmetic."""
    rng = Random(ANCHOR)
    draws = 0
    start = process_time()
    while True:
        draws += 1
        q = 2**BITS[-1]+2*rng.getrandbits(BITS[-1]-1)+1
        if fmpz(q).is_probable_prime() and fmpz(q).is_prime():
            break
    assert draws == 89 and q.bit_length() == 1877
    print("Proven seed, draws, digits, CPU seconds", draws, len(str(q)), process_time()-start)
    bits = BITS[-2]
    size = bits//128
    length = size*GROUPS
    x = 1 << bits
    step = Q*q
    residue = 1+q*((RESIDUE-1)*pow(q, -1, Q) % Q)
    first = x+(residue-x) % step
    wheel = int(fmpz.primorial_ui(length))
    period = 1+wheel*((x//step-1)//wheel)
    assert x <= first < first+(period-1)*step < 2*x <= q**3
    assert all(gcd(i, period) == 1 for i in range(1, length))
    a, b = rng.randrange(period), rng.randrange(period)
    numbers = [first+step*((a+i*b) % period) for i in range(length)]
    assert len(set(numbers)) == length and all(n % Q == RESIDUE and n % q == 1 for n in numbers)
    print("Grid size, wheel and period bits", length, wheel.bit_length(), period.bit_length())
    return q, numbers, size, rng


def classify(q, numbers):
    """Build an exact prime bit for this control. Each zero has an explicit exclusion."""
    start = process_time()
    wheel = fmpz.primorial_ui(65536)
    survivors = [i for i, n in enumerate(numbers) if fmpz(n).gcd(wheel) == 1]
    print("Small-prime exclusions, CPU seconds", len(numbers)-len(survivors), process_time()-start)
    start = process_time()
    witnesses = {}
    for i in survivors:
        n = fmpz(numbers[i])
        k = (n-1)//q
        r = pow(fmpz(2), k, n)
        if pow(r, q, n) != 1:
            continue  # Fermat failure since every n is odd
        if r == 1:
            raise ArithmeticError("Inconclusive base 2, use another witness")
        assert (r-1).gcd(n) == 1 and discriminant_allows_prime(int(k), q)
        witnesses[i] = int(r)
    print("Power tests, proven positions, CPU seconds", len(survivors), list(witnesses),
          process_time()-start)
    return witnesses


def decode_grid(witnesses, size, rng):
    counts = [0]*GROUPS
    tags = [0]*GROUPS
    for i in witnesses:
        g, j = divmod(i, size)
        counts[g] += 1
        tags[g] ^= packed(GEN**j)
    response = read(counts, tags, size, rng)
    s, u, word, index = response
    chosen = buckets(s, u)
    hits = [i for i in witnesses if i//size+1 in chosen]
    assert hits == [index]
    exponent = chosen.index(index//size+1)*size+index % size+1
    assert word == packed(GEN**exponent)
    print("First word, selector, second word, selected position", response)
    return index


def verify_stored(path):
    """Independent check with Python integers. The only FLINT proof is the seed."""
    data = loads(path.read_text())
    q = int(data["seed"])
    if q.bit_length() != 1877 or not fmpz(q).is_prime():
        raise ValueError("Invalid child prime")
    results = set()
    for item in data["parents"]:
        n, r = int(item["prime"]), int(item["witness"])
        if not (2**5627 <= n < 2**5628 <= q**3 and 1 < r < n and (n-1) % q == 0):
            raise ValueError("Invalid certificate domain")
        if pow(r, q, n) != 1 or gcd(r-1, n) != 1:
            raise ValueError("Invalid order proof")
        product, remainder = divmod((n-1)//q-1, q)
        delta = (remainder+1)**2-4*product
        if product > 0 and delta >= 0 and isqrt(delta)**2 == delta:
            raise ValueError("Rejected by cubic criterion")
        results.add(n)
        print(item["index"], len(str(n)), "digits, SHA-256 decimal", sha256(str(n).encode()).hexdigest())
    if len(results) != 2:
        raise ValueError("Expected two distinct parents")
    return results


def run():
    bounds()
    q, numbers, size, rng = fixed_grid()
    witnesses = classify(q, numbers)
    index = decode_grid(witnesses, size, rng)
    assert list(witnesses) == [406, 854] and index == 854
    data = {"seed": str(q), "selected_index": index,
            "parents": [{"index": i, "prime": str(numbers[i]), "witness": str(r)}
                        for i, r in witnesses.items()]}
    if CERTIFICATE.exists():
        assert data == loads(CERTIFICATE.read_text())
    else:
        CERTIFICATE.write_text(dumps(data, indent=2)+"\n")
    assert verify_stored(CERTIFICATE) == {numbers[i] for i in witnesses}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    run()
