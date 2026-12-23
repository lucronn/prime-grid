"""Find all forbidden heights by four discrete logarithms per eligible prime."""
from hashlib import sha256
import json
from math import isqrt, log, prod
from pathlib import Path
import sys

from flint import fmpz

START = 166_096_404
COUNT = 1 << 27
BOUND = 1 << 20


def check(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def primes(limit):
    sieve = bytearray([1])*(limit+1)
    for q in range(2,isqrt(limit)+1):
        if sieve[q]:
            sieve[q*q::q] = bytes((limit-q*q)//q+1)
    return [i for i in range(2,limit+1) if sieve[i]]


def multiply(x, y, q):
    a,b = x
    c,d = y
    return (a*c-7*b*d)%q, (a*d+b*c)%q


def power(z, n, q):
    result = (1,0)
    while n:
        if n%2:
            result = multiply(result,z,q)
        n //= 2
        z = multiply(z,z,q)
    return result


def discrete_logs(w, targets, size, q):
    """Determine exact order and all solutions, even when w is a proper power."""
    order = size
    for divisor, multiplicity in fmpz(size).factor():
        for _ in range(multiplicity):
            smaller = order//int(divisor)
            if power(w,smaller,q) != (1,0):
                break
            order = smaller
    active = [z for z in targets if power(z,order,q) == (1,0)]
    if not active:
        return order,[]
    width = isqrt(order*len(active))+1
    babies = {}
    value = (1,0)
    for i in range(min(width,order)):
        babies[value] = i
        value = multiply(value,w,q)
    jump = power(w,-width%order,q)
    residues = []
    for target in active:
        value = target
        for j in range(0,order,width):
            if value in babies:
                residues.append((j+babies[value])%order)
                break
            value = multiply(value,jump,q)
        else:
            raise ArithmeticError("torus member missing")
    return order, sorted(set(residues))


def forbidden(q):
    if q == 7:
        return 7,[0,1,3,4]
    root2 = int(fmpz(2).sqrtmod(q))
    root3 = int(fmpz(-3).sqrtmod(q))
    quarter = pow(4,-1,q)
    w = -3*quarter%q, quarter
    # 1/lambda^3 = (-5+sqrt(-7))/16.
    inverse = pow(16,-1,q)
    targets = []
    for t in (root2,-root2):
        for b in (root3,-root3):
            z = multiply((-6+7*t, t*(t-1)*b), (-5*inverse,inverse), q)
            check((z[0]**2+7*z[1]**2)%q == 1,"norm")
            targets.append(z)
    character = 1 if q%7 in (1,2,4) else -1
    return discrete_logs(w,targets,q-character,q)


def index(h,q):
    # Independent X_h calculation via a second-order recurrence with forcing.
    # T_h = 7 X_h - 12*2^h. Include q=7 by lifting the modulus.
    mod = 7*q
    a, b, norm = 2, -3, 1
    for bit in bin(h)[2:]:
        # Compute Lucas traces at indices h and h+1 using norm 4.
        # The running norm is initialized at 1 for exponent zero.
        if bit == "0":
            a,b = (a*a-2*norm)%mod, (a*b+3*norm)%mod
            norm = norm*norm%mod
        else:
            a,b = (a*b+3*norm)%mod, (b*b-8*norm)%mod
            norm = 4*norm*norm%mod
    # lambda^3 = -lambda^2-4.
    return ((12*pow(2,h,mod)-b-4*a)%mod)//7


def sieve(rows, first, length):
    live = bytearray([1])*length
    for _,period,roots in rows:
        for residue in roots:
            start = (residue-first)%period
            if start < length:
                live[start::period] = bytes((length-1-start)//period+1)
    return live


def scan():
    trial = primes(BOUND)
    rows = []
    counts = {}
    for q in trial:
        if q%48 not in (1,7):
            continue
        period, residues = forbidden(q)
        for h in residues:
            check((pow(2,2*h+3,q)-index(h,q)**2)%q == 0,"residue")
        counts[len(residues)] = counts.get(len(residues),0)+1
        if residues:
            rows.append((q,period,residues))
    alpha = prod(1-1/q for q in trial)
    total = 0
    samples = []
    low,high = 0.,0.
    digest = sha256()
    chunk = 1 << 22
    for first in range(START,START+COUNT,chunk):
        mask = sieve(rows,first,chunk)
        digest.update(mask)
        total += sum(mask)
        if not samples:
            samples = [first+j for j,flag in enumerate(mask[:4096]) if flag][:8]
        width = 1 << 16
        for i in range(0,chunk,width):
            h = first+i
            count = mask.count(1,i,i+width)
            low += count/(alpha*(2*(h+width-1)+3)*log(2))
            high += count/(alpha*2*h*log(2))
    return dict(lower=START, count=COUNT, limit=BOUND, odd_trial_primes=len(trial)-1,
                root_counts={str(k):v for k,v in sorted(counts.items())},
                progressions=sum(len(row[2]) for row in rows),
                survivors=total, first=samples, sha256=digest.hexdigest(),
                inverse_survival=round(1/alpha,8),
                modeled_mass=[round(low,6),round(high,6)]),rows


if __name__ == "__main__":
    result,_ = scan()
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as output:
            json.dump(result,output,indent=2)
            output.write("\n")
    check(result == json.loads(path.read_bytes()),"record changed")
    print(result)
