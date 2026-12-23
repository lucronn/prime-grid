"""Test both diagonal shifts on the 62 saved prize-size rows and bound further screening."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd, prod

from flint import ctx
import numpy as np

from grid_radial_common import scales
from grid_radial_common_density import BATCHES, CAP
from grid_radial_eisenstein import MASK_DIGEST
from grid_radial_screen import choose_rows
from grid_radial_walk import ROW_DIGEST, RESIDUES
from grid_radial_walk_extend import END, PACKED
from grid_radial_walk_screen import initial
from grid_six_tracks import CUTOFF, TRACKS, WIDTH
from grid_strip_holdout import small_primes

# Replace the two viewer strides by B and B-2, keeping all pixel displacements.
OFFSETS = [(s-(WIDTH+1),h) for s,h in TRACKS]


def duplicates():
    """List scales that would silently count the same number twice."""
    roots = set()
    for (s,h),(t,k) in combinations(OFFSETS,2):
        if s!=t and (k-h)%(s-t)==0 and (k-h)//(s-t)>0:
            roots.add((k-h)//(s-t))
    return sorted(roots)


def allowed(prime,rows):
    """Each residue of a selects one 62-bit mask of rows that survive all six tests."""
    full = (1<<len(rows))-1
    table = [full]*prime
    for i,b in enumerate(rows):
        for d,h in OFFSETS:
            slope = (b+d)%prime
            if slope:
                root = (-1-h)*pow(slope,-1,prime)%prime
                table[root] &= ~(1<<i)
            elif (1+h)%prime==0:
                table = [word & ~(1<<i) for word in table]
    return np.array(table,dtype=np.uint64)


def read_masks():
    assert sha256(PACKED.read_bytes()).hexdigest()==MASK_DIGEST
    assert sha256(RESIDUES.read_bytes()).hexdigest()==ROW_DIGEST
    rows = [int(u) for u in choose_rows()]
    assert len(rows)==BATCHES
    values = np.array(scales(),dtype=np.uint64)
    base = initial()[-1]
    later = np.fromfile(PACKED,dtype="<u8")
    assert np.all((base & later)==later)
    duplicate = np.isin(values,duplicates())
    print("Repeated labels at a =",values[duplicate].tolist())
    count = lambda words:int(np.bitwise_count(words).sum())
    assert count(later)==9_975_704
    print("All survivors, duplicate rows removed at 65,536 and 262,144",
          count(base),count(later),count(base[duplicate]),count(later[duplicate]))
    chosen = base.copy()
    chosen[duplicate] = 0
    print("Distinct positions through 65,536 and 262,144",count(chosen),count(chosen & later))
    wheel = 1
    for p in small_primes(CUTOFF):
        wheel *= p
        chosen &= allowed(p,rows)[values%p]
        if p in (7,17,37,CUTOFF):
            m,n = count(chosen),count(chosen & later)
            print("Joint cutoff, picks, later passes and fraction",p,m,n,n/m)
    assert np.all(chosen[values%17==0]==0) and np.all(chosen[values%37==0]==0)
    assert 17*37==629
    # Check entire words by individual gcds on examples with and without matches.
    sample = np.concatenate([np.flatnonzero(chosen)[:32],np.flatnonzero(~chosen & base)[:32],
                             np.flatnonzero(duplicate),np.arange(0,len(values),8191)])
    residues = [u%wheel for u in rows]
    for pos in np.unique(sample):
        a = int(values[pos])
        direct = 0
        if not duplicate[pos]:
            for i,b in enumerate(residues):
                if int(base[pos])>>i&1 and all(gcd(1+(b+d)*a+h,wheel)==1 for d,h in OFFSETS):
                    direct |= 1<<i
        assert direct==int(chosen[pos])
    print("Checked gcds on complete 62-bit words",len(np.unique(sample)))
    print("Positions forced out by 17 or 37 alone before and after",
          *(count(words[(values%17==0)|(values%37==0)]) for words in (base,later)))


def conditional_ratio(a,primes):
    """Exact local ratio for center survival given the other five, under uniform residues."""
    offsets = [d*a+h for d,h in OFFSETS if (d,h)!=(0,0)]
    assert len(set([0]+offsets))==6
    ratio = Fraction(1)
    for p in primes:
        assert p>5 and a%p
        other = {x%p for x in offsets}
        total = p-len(other)
        good = total-int(0 not in other)
        ratio *= Fraction(p*good,(p-1)*total)
    return ratio


def bound():
    assert END==2**18 and CAP+1155<END**2
    # The only possible coincidences with the center involve 2(a ± 1155).
    assert set(OFFSETS)=={(0,-630),(0,0),(0,630),(-2,-2310),(-2,0),(-2,2310)}
    assert 1155 in duplicates()
    upper = Fraction(END+1,END)**2
    # M from the walk, and the bit length of the primorial through 100 million.
    assert 221_245_904 - 144_251_803 > 76_000_000
    # Product over ALL integers is a lower bound for the five-neighbor pass rate.
    bottom = prod(Fraction(END-j,100_000_000-j) for j in range(5))
    assert bottom>Fraction(1,2**43)
    assert (upper-1+Fraction(1,2**100))*10**6 < Fraction(763,100)
    print("Conditional ratio upper, minimum joint pass rate",float(upper),float(bottom))
    for a in (1,11,29,100):
        primes = [13,17,23]
        assert all(a%p for p in primes)
        sizes = [0,0,0]
        period = prod(primes)
        for b in range(period):
            n = 1+b*a
            ok = gcd(n,period)==1
            others = all(gcd(n+d*a+h,period)==1 for d,h in OFFSETS if (d,h)!=(0,0))
            sizes[0] += ok
            sizes[1] += others
            sizes[2] += ok and others
        assert Fraction(period*sizes[2],sizes[0]*sizes[1])==conditional_ratio(a,primes)
    print("CRT controls",4*period)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    bound()
    read_masks()
