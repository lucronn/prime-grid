"""Compact 5-adic readout from exact balanced-grid checkpoints and a carry check."""
from collections import Counter
from math import prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz_poly
import numpy as np

from grid_parallel_sqjoint import checkpoints, halves
from grid_parallel_sqprimitive import HEIGHT, LAST, exponents


COUNT_MOD = 5**12
SINGLE_MOD = 5**13
PAIR_MOD = 5**25
SLOPE = 143_538_428
D1, K1 = 27_988_182, 16_455_187
D2, K2 = 91_668_257, 53_894_830


def certify():
    beta = (arb(3).log()/arb(2).log()-1)/2
    assert 16*pow(256,SLOPE,SINGLE_MOD) % SINGLE_MOD == 81
    assert K2*D1-K1*D2 == 1
    e1 = (SLOPE-beta)*D1 - COUNT_MOD*K1
    e2 = (SLOPE-beta)*D2 - COUNT_MOD*K2
    assert 0 < e1 < 3 and -1 < e2 < 0
    assert D2 + LAST < COUNT_MOD and D1 + 3*LAST < COUNT_MOD
    print("Lattice certificate",e1,e2)


def decode_single(height, residue):
    """Invert a supplied singleton residue. The prime count is a separate input."""
    scale = 36*pow(16,height,SINGLE_MOD)
    target = (residue-1)*pow(scale,-1,SINGLE_MOD) % SINGLE_MOD
    if target % 5 != 1:
        raise ValueError("Invalid singleton residue")
    z = 0
    place = 1
    while place < COUNT_MOD:
        modulus = 25*place
        z = next(z+j*place for j in range(5)
                 if pow(256,z+j*place,modulus) == target % modulus)
        place *= 5
    x = -(D2*(1-z) // COUNT_MOD)
    y = -(D1*z // COUNT_MOD)
    r = D1*x + D2*y
    if not 1 <= r <= LAST:
        raise ValueError("Position outside grid")
    beta = (arb(3).log()/arb(2).log()-1)/2
    offset = int((beta*r).floor().unique_fmpz())
    if (SLOPE*r-offset) % COUNT_MOD != z:
        raise ValueError("Residue does not encode a grid position")
    return r


def decode_pair(height, product, total):
    """Given two prime labels, total is their sum, including both constant terms."""
    disc = (total*total-4*product) % PAIR_MOD
    if not disc:
        raise ValueError("Two distinct positions are required")
    scale = 1
    while disc % 25 == 0:
        disc //= 25
        scale *= 5
    root = next(a for a in (1,2) if (a*a-disc) % 5 == 0)
    place = 5
    while place*scale < SINGLE_MOD:
        step = (disc-root*root)//place * pow(2*root,-1,5) % 5
        root += step*place
        place *= 5
    halves_of_sum = [(total+sign*scale*root)*pow(2,-1,SINGLE_MOD) % SINGLE_MOD
                     for sign in (-1,1)]
    return sorted(decode_single(height,n) for n in halves_of_sum)


def decode_group(height, count, product, sums):
    """Recover up to five positions by lifting the monic polynomial's roots."""
    if not 1 <= count <= 5 or len(sums) != count-1:
        raise ValueError("Use k-1 power sums for 1 <= k <= 5")
    modulus = 5**(12*count+1)
    coefficients = [1]
    for degree in range(1,count):
        term = sum(coefficients[-j]*sums[j-1] for j in range(1,degree+1))
        coefficients.append(-term*pow(degree,-1,modulus) % modulus)
    coefficients.append((-1)**count*product % modulus)
    polynomial = fmpz_poly(coefficients[::-1])
    prefixes = [0]
    place = 1
    while place < SINGLE_MOD:
        children = []
        for low in prefixes:
            shifted = polynomial(fmpz_poly([low,place]))
            primitive = shifted//shifted.content()
            children.extend(low+digit*place for digit in range(5)
                            if primitive(digit) % 5 == 0)
        prefixes = children
        place *= 5
    if len(prefixes) != count:
        raise ValueError("Incomplete or inconsistent moments")
    return sorted(decode_single(height,n) for n in prefixes)


def reduced():
    counts = Counter()
    checked = 0
    hits = 0
    for height in range(7,84,2):
        groups = halves(height)
        for subset in ([2],[3],[2,3]):
            precision = 5**37
            product = 1
            count = 0
            shifts = [0,0]
            expected = []
            for ell in subset:
                labels = groups[ell]
                first,last = checkpoints(labels,ell)
                product *= int(last % precision)*pow(int(first),-1,precision)
                product %= precision
                for item in labels:
                    # Restrict the two full gcds, preserving the group's exponents.
                    start = int(first.gcd(item.n))
                    end = int(last.gcd(item.n))
                    count += pow(2-start,12,COUNT_MOD)-pow(2-end,12,COUNT_MOD)
                    shifts[0] += end-start
                    shifts[1] += end**2-start**2
                    if item.n.is_prime():
                        assert (start,end) == (1,item.n)
                        expected.append(item.r)
                    else:
                        assert start == end
            count %= COUNT_MOD
            assert count == len(expected)
            counts[count] += 1
            if count == 0:
                assert product == 1
            else:
                modulus = 5**(12*count+1)
                sums = [(value+count) % modulus for value in shifts[:count-1]]
                assert decode_group(height,count,product,sums) == expected
            if count == 1:
                assert [decode_single(height,product % SINGLE_MOD)] == expected
            if count == 2:
                assert decode_pair(height,product % PAIR_MOD,sums[0]) == expected
            if len(subset) == 2:
                checked += sum(map(len,groups.values()))
                hits += count
    print("Reduced labels, primes, group counts",checked,hits,sorted(counts.items()))


def supplied():
    def label(r,modulus=PAIR_MOD):
        v,_ = exponents(r)
        return (1+36*pow(16,v,modulus)*pow(81,r,modulus)) % modulus

    rng = Random(52397582)
    pairs = [(1,12_736_016),(1,LAST),(LAST//2,LAST//2+1)]
    pairs.extend(sorted(rng.sample(range(1,LAST+1),2)) for _ in range(1000))
    left,right = map(label,pairs[0])
    assert (right-left) % COUNT_MOD == 0 and (right-left) % SINGLE_MOD != 0
    for a,b in pairs:
        u,v = label(a),label(b)
        assert decode_single(HEIGHT,u % SINGLE_MOD) == a
        assert decode_single(HEIGHT,v % SINGLE_MOD) == b
        assert decode_pair(HEIGHT,u*v % PAIR_MOD,(u+v) % PAIR_MOD) == [a,b]
    print("Supplied pairs, including collision mod 5^12",len(pairs))
    for count in range(1,6):
        modulus = 5**(12*count+1)
        for _ in range(50):
            positions = sorted(rng.sample(range(1,LAST+1),count))
            values = [label(r,modulus) for r in positions]
            sums = [sum(n**j for n in values) % modulus for j in range(1,count)]
            decoded = decode_group(HEIGHT,count,prod(values) % modulus,sums)
            assert decoded == positions
    print("Supplied groups of sizes one through five",250)


def square_controls():
    """Compare the low-digit phase and its witness on complete rectangles."""
    for modulus in (2917, 65_545, 746_497):
        for ell in (2,3):
            width = 1
            while (ell*width)**2 <= modulus:
                width *= ell
            height = modulus//width
            x = np.arange(height*width,dtype=np.int64).reshape(height,width)
            reduced_square = x*x % modulus
            quotient = x*x // modulus
            assert np.all((x*x-quotient) % ell == reduced_square % ell)
            output = np.exp(2j*np.pi*(reduced_square % ell)/ell)
            frequency = (modulus-1)//ell
            phases = (frequency*reduced_square % modulus)/modulus+1/(2*ell)
            witness = np.exp(2j*np.pi*phases)
            correlation = np.vdot(witness,output).real/x.size
            operator = np.linalg.norm(witness,ord=2)**2/height
            singular = np.linalg.svd(output,compute_uv=False)
            required = int(np.searchsorted(np.cumsum(singular**2),15*x.size/16))+1
            assert correlation >= 0.48 and operator < 5 and required > width/150
            print("P, base, width, correlation, norm^2/H, rank at RMS 1/4",
                  modulus,ell,width,round(correlation,5),round(operator,5),required)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    certify()
    reduced()
    supplied()
    square_controls()
    print("CPU seconds",round(process_time()-start,4))
