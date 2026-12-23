"""Connect the mixed short carry to scaled octet transforms at reduced lengths."""

from argparse import ArgumentParser
from collections import Counter
from math import gcd
from pathlib import Path
from random import Random

import numpy as np
from flint import ctx

from gfn_family_four_repack_mixed import (
    BALANCED, N, R, REFERENCE, Bank, base, center, fields, load, reduce_word, square, value,
)
from gfn_half_fold_check import half_fold
from gfn_skip_middle_cut import root, times


def check_domains(live, primes):
    # B is an eighth power since 2 is square modulo each field. A root
    # of B^N = -1 therefore requires 2^24 | q-1. Test each such q directly.
    for q in primes:
        assert (q-1) % (N//4) == 0 and q < R//2
        assert 8*(q//2)**2 < q*R < 1 << 63
        if (q-1) % (16*N) == 0:
            for i in range(0,len(live),65536):
                z = live[i:i+65536] % q
                y = 2*z*z % q
                for _ in range(22):
                    y = y*y % q
                assert not np.any(y == q-1)
            print("Full-size denominator checks", q, len(live))
    aligned = 0
    for q in primes[:10]:
        multiples = np.arange((int(live[0])+q-1)//q*q, int(live[-1])+1, q, dtype=np.uint64)
        aligned += int(np.sum(live[live.searchsorted(multiples)] == multiples))
    print("S fields dividing B on live entries", aligned)
    # At the smallest B even an ideal 21-word product misses this
    # coefficient with every input digit B/2 and no negative wraps.
    lo = base(int(live[0]),20)
    ideal = (R//2-1)**21
    assert ideal < N*(lo//2)**2
    print("Maximum ideal ratio, all-half load",ideal/lo**2,N//4)


def witness(q):
    """Two distinct overflow cases in the signed narrow terminal."""
    assert q == 2114977793
    x = q//2
    b = half_fold(1 << 29,q)
    assert 2*b < -(1 << 31)
    beta = pow(pow(3,(q-1)//(1 << 18),q),301,q)
    assert pow(beta,1 << 17,q) == q-1
    y = times(x,beta,q,True)
    raw = x*(x+7*y)
    assert raw >= 1 << 63 and abs(x*(x+7*center(y,q))) < 1 << 63
    # Two siblings share an unwrapped coefficient of degree seven.
    assert 8*x*x < 1 << 63 <= 16*x*x
    print("Signed fold, root, weighted, old sum, joint sum", b,beta,y,raw,16*x*x)


def multiply(x, w, q):
    """Word-for-word unsigned Shoup multiplication with an exact root."""
    assert 0 <= x < 2*q and 0 <= w < q
    quotient = x*(R*w//q) >> 32
    y = (x*w-quotient*q) % R
    assert 0 <= y < 2*q and (y-x*w) % q == 0
    return y


def centered(x, q):
    assert 0 <= x < 2*q
    h = q//2
    y = x-(0 if x <= h else q if x <= h+q else 2*q)
    assert y == center(x,q)
    return y


def octet(words, q, beta, step, damage):
    """Compute x²/R in X^8 = beta, optionally solving (X-B)k = Xc there."""
    twist = beta
    if step and damage != "twist":
        twist = beta*pow(step,-8,q) % q
    x = [centered(u,q) for u in words]
    z = {i: centered(multiply(words[i],twist,q),q) for i in range(4,8)}
    raw = [0]*8
    for i in range(8):
        for j in range(i,8):
            k = i+j
            first = x[i] if i == j else 2*x[i]
            assert abs(first) < R//2
            raw[k % 8] += first*(x[j] if k < 8 else z[j])
            assert abs(raw[k % 8]) < 1 << 63
    reduced = [reduce_word(t,q) % q for t in raw]
    if not step:
        return reduced
    # Multiplying the degree-i input by B^i turns the recurrence
    # into a prefix sum. The first value follows from the wrap.
    prefixes = []
    total = 0
    for t in reduced:
        prefixes.append(total)
        total += t
        if total >= q:
            total -= q
    factor = beta*pow(beta-pow(step,8,q),-1,q) % q
    initial = 0 if damage == "correction" else multiply(total,factor,q) % q
    return [initial+q-t for t in prefixes]


def plane(image, q, step, damage=None):
    """Recursively split X^n+1 down to octets and undo the input weights."""
    n = len(image)
    blocks = n//8
    assert n >= 16 and N % n == 0
    omega = root(q,2*blocks)

    def transform(data, exponent):
        if len(data) == 8:
            return octet(data,q,pow(omega,exponent,q),step,damage)
        assert exponent % 2 == 0
        w = pow(omega,exponent//2,q)
        half = len(data)//2
        left, right = [], []
        for a,b in zip(data[:half],data[half:],strict=True):
            x = a % q
            y = multiply(b,w,q) % q
            left.append(x+y)
            right.append(x+q-y)
        low = transform(left,exponent//2)
        high = transform(right,exponent//2+blocks)
        mirrored = -pow(w,-1,q) % q
        plain, weighted = [], []
        for a,b in zip(low,high,strict=True):
            x,y = a % q,b % q
            plain.append(x+y)
            weighted.append(multiply(y+q-x,mirrored,q))
        return plain+weighted

    weights = [pow(step or 1,i,q) for i in range(8)]
    data = [multiply(x % q,weights[i%8],q) for i,x in enumerate(image)]
    result = transform(data,blocks)
    # Include the missing long layers in the numerical normalization.
    inverse = [(N//n)*pow(t,-1,q) % q for t in weights]
    return [centered(multiply(x,inverse[i%8],q),q) for i,x in enumerate(result)]


def connected(bank, z, n, rng, stats):
    B = base(z,20)
    modulus = B**n+1
    assert gcd(modulus,bank.S*bank.T) == 1
    decoder = B*pow(bank.S,-1,modulus) % modulus
    digits = [rng.randint(-B,B) for _ in range(n)]
    target = decoder*value(digits,B) % modulus
    for index,a in enumerate((3,1,1,3,3,1,3,1)):
        columns = []
        for j,q in enumerate(bank.left+bank.right):
            step = B % q if j < 10 else 0
            image = [x*bank.scales[j] % q for x in digits]
            words = plane(image,q,step)
            if step and index == 0:
                for fault in ("twist","correction"):
                    assert plane(image,q,step,fault) != words
                    stats[fault] += 1
            columns.append(words)
        draws = [rng.randrange(8192)*8+4 for _ in digits]
        digits = bank.update(square(digits),B,a,draws,stats,transformed=columns)
        target = a*target**2 % modulus
        assert decoder*value(digits,B) % modulus == target
        stats["squares"] += 1


def run(path):
    live = load(path,"<u8",REFERENCE[40][2])
    first,last = int(live[0]),int(live[-1])
    narrow,wide = fields(20)
    check_domains(live,wide[:19]+narrow[:3])
    witness(wide[10])
    # In an aligned S field, (X-B)k=Xc reduces to k=c.
    for q in wide[:10]:
        v = [q//2,-q//2,0,1]*8
        expected = [center(x*(N//8)*pow(R,-1,q),q) for x in square(v)]
        assert plane(v,q,base(q,20) % q) == expected
    for parity in (0,1):
        bank = Bank(wide[:19-parity]+narrow[:2+parity],parity)
        bank.bounds(base(first,20),base(last,20))
        rng = Random(20261223994)
        stats = Counter()
        for z in (first,BALANCED,last):
            for n in (16,32,64):
                connected(bank,z,n,rng,stats)
        assert stats["squares"] == 72 and stats["residues"] == 56448
        assert stats["twist"] == stats["correction"] == 90
        print("Connected",dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable transform checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live",type=Path)
    with ctx.workprec(224):
        run(parser.parse_args().live)
