"""Exact GF(2) bit-matrix ranks for pruned T_3 iterations. Use --record once."""
import json
from pathlib import Path
import sys

from check import require, terms


def combine(rows, mask):
    out = 0
    while mask:
        i = mask.bit_length()-1
        out ^= rows[i]
        mask ^= 1 << i
    return out


def transpose(rows, width):
    output = [0]*width
    for i,mask in enumerate(rows):
        while mask:
            j = mask.bit_length()-1
            output[j] |= 1 << i
            mask ^= 1 << j
    return output


def width_after(chain, i):
    return 1 if i+1 == len(chain) else len(chain[i+1][0])


def reverse(chain):
    return [tuple(transpose(matrix, width_after(chain,i)) for matrix in chain[i])
            for i in reversed(range(len(chain)))]


def reachable(chain):
    """Use row elimination to retain a basis of reachable vectors at every cut."""
    basis = [1]
    compressed = []
    for pair in chain:
        pivots = {}
        new_basis = []

        def encode(value):
            mask = 0
            while value:
                index = value.bit_length()-1
                if index not in pivots:
                    pivots[index] = (value, 1 << len(new_basis))
                    new_basis.append(value)
                row, bit = pivots[index]
                value ^= row
                mask ^= bit
            return mask

        compressed.append(tuple([encode(combine(rows,v)) for v in basis] for rows in pair))
        basis = new_basis
        require(basis, "zero polynomial in nonzero controls")
    require(basis == [1], "wrong terminal rank")
    return compressed


def minimize(chain):
    # The reverse pass also identifies states with identical suffix evaluations.
    return reverse(reachable(reverse(reachable(chain))))


ADDITIONS = [(0,0), (3,1), (4,4)]
CARRIES = [(3,1)]
for left,right in CARRIES:
    for a,b in ADDITIONS:
        successor = ((left+a)//2, (right+b)//2)
        if successor not in CARRIES:
            CARRIES.append(successor)


def monomial(k):
    n = (1 << k) + 5
    return [([1-bit],[bit]) for bit in ((n >> i)&1 for i in range(k+1))]


def step(chain):
    # Input exponent 3+3a+4b, output exponent 1+a+4b, no common bits of a,b.
    work = []
    for i,pair in enumerate(chain):
        width = width_after(chain,i)
        outputs = ([],[])
        for c,d in (CARRIES if i else CARRIES[:1]):
            partial = ([0]*len(pair[0]), [0]*len(pair[0]))
            for a,b in ADDITIONS:
                source, target = (c+a)%2, (d+b)%2
                carry = ((c+a)//2, (d+b)//2)
                if i+1 == len(chain) and carry != (0,0):
                    continue
                shift = 0 if i+1 == len(chain) else CARRIES.index(carry)*width
                for j,row in enumerate(pair[source]):
                    partial[target][j] ^= row << shift
            for target in (0,1):
                outputs[target].extend(partial[target])
        work.append(outputs)
    return minimize(work)


def below(chain, limit):
    """Intersect the output with d < limit via the borrow bit of d-limit."""
    work = []
    for i,pair in enumerate(chain):
        width = width_after(chain,i)
        outputs = ([],[])
        bit = (limit >> i)&1
        for prior in range(2 if i else 1):
            for digit,rows in enumerate(pair):
                borrow = int(digit < prior + bit)
                if i+1 == len(chain):
                    outputs[digit].extend(rows if borrow else [0]*len(rows))
                else:
                    outputs[digit].extend(row << (width*borrow) for row in rows)
        work.append(outputs)
    return minimize(work)


def coefficient(chain,n):
    value = 1
    for i,pair in enumerate(chain):
        value = combine(pair[(n >> i)&1],value)
    return value


def direct_rank(support, j):
    rows = {}
    for n in support:
        lo = n % (1 << j)
        rows[lo] = rows.get(lo,0) ^ (1 << (n >> j))
    pivots = {}
    for vector in rows.values():
        while vector:
            top = vector.bit_length()-1
            if top not in pivots:
                pivots[top] = vector
                break
            vector ^= pivots[top]
    return len(pivots)


def controls():
    checks = 0
    for k in (10,11):
        chain = monomial(k)
        support = {(1 << k) + 5}
        for r in range(1,5):
            chain = step(chain)
            next_set = set()
            for n in support:
                next_set.symmetric_difference_update(terms(n))
            support = next_set
            limit = max(min(support)+1, ((1 << k) + 1000)//(3**r))
            for test,expected in [(chain,support),(below(chain,limit),{n for n in support if n<limit})]:
                observed = {n for n in range(1 << (k+1)) if coefficient(test,n)}
                require(observed == expected, "coefficient mismatch")
                for j in range(1,k+1):
                    require(len(test[j][0]) == direct_rank(expected,j), "rank mismatch")
                    checks += 1
    return checks


def measurements(k):
    N = 5 * 3**62
    candidate = N - (1 << k)
    require(0 < candidate < (8 << k), "family size")
    chain = monomial(k)
    ranks = []
    for r in range(1,6):
        chain = step(chain)
        j = 4*r+8
        require(min(1 << k,candidate) > (1 << (13*r+13)), "outside bound")
        limit = ((N//(3**r)+1) >> j) << j
        prefix = below(chain,limit)
        rank = len(prefix[j][0])
        require(rank >= 3**(r-1), "violates rank bound")
        ranks.append(dict(r=r, full=len(chain[j][0]), prefix=rank, lower=3**(r-1)))
    return dict(u=31,k=k,ranks=ranks)


if __name__ == "__main__":
    require(sys.argv[1:] in ([],["--record"]), "use --record or no arguments")
    require(13*25_000_000+13 < 332_192_804, "target parameters")
    data = dict(direct_rank_checks=controls(), results=[measurements(k) for k in (99,100)])
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as output:
            json.dump(data,output,indent=2)
            output.write("\n")
    require(json.loads(path.read_bytes()) == data, "changed controls")
    print(data)
