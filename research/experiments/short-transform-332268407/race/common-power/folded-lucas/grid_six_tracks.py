"""Replay the two winning unit diagonals and compare their joint hits on new rows."""
from collections import Counter
from hashlib import sha256
from math import isqrt, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_record_pixels import GRID, LAST, WIDTH, viewer_rows
from grid_strip_holdout import Score, small_primes

RADIUS = WIDTH//2
GAPS = (630, 2310)
TRACKS = tuple((s, h) for s,g in zip((WIDTH+1,WIDTH-1),GAPS,strict=True) for h in (-g,0,g))
CENTER = 1
LIMIT = RADIUS - max(GAPS)
FIRST = 2**22+1
COUNT = 2**22
BLOCK = 4096
CUTOFF = 251


def labels(j):
    return [1+s*j+h for s,h in TRACKS]


def viewer():
    """Read the six sieved lines from the HTML and check every reflected coordinate."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    data = viewer_rows(f"""
    const W={WIDTH}, C=(W-1)/2, both=true, length={LIMIT};
    {mapping}
    for (const [stride,shift] of {[list(line) for line in TRACKS]}) {{
        const line=primeProgression(1+stride*length+shift,length,stride);
        for (let j=1;j<=length;j++) {{
            const dx=(stride-W)*j+shift;
            for (const sign of [-1,1]) {{
                const x=C+sign*dx, y=C+sign*j;
                if (x<0 || x>2*C || numberAt(x,y)!==1+stride*j+shift)
                    throw Error("Wrong grid coordinate");
            }}
        }}
        process.stdout.write(line.reverse());
    }}
    """)
    visible = np.frombuffer(data,dtype=np.uint8).reshape((6,LIMIT))
    check = np.array([[fmpz(n).is_prime() for n in labels(j)] for j in range(1,LIMIT+1)])
    assert np.array_equal(check.T,visible)
    winners = np.flatnonzero(visible.all(axis=0))+1
    assert winners.tolist()==[12080] and len(set(labels(12080)))==6
    print("Visible counts by number of hits",np.bincount(visible.sum(axis=0).astype(int)))
    print("Winner and six labels",winners.tolist(),labels(int(winners[0])))
    # Recheck both winning placements with the actual clipping at each edge.
    for step,gap in zip((WIDTH+1,WIDTH-1),GAPS,strict=True):
        score = Counter()
        for j in range(1,RADIUS+1):
            n = 1+step*j
            if not fmpz(n).is_prime():
                continue
            for sign in (-1,1):
                x = RADIUS+sign*(step-WIDTH)*j-gap
                if 0<=x<WIDTH and fmpz(n-sign*gap).is_prime():
                    score[sign]+=1
        print("Step, shift, upper, lower",step,-gap,score[-1],score[1])
        assert (score[-1],score[1])==((368,422) if gap==630 else (658,610))
    return visible


def forbidden(p):
    """All row residues that force a composite in at least one track, above the grid."""
    residues = set()
    for s,h in TRACKS:
        if s%p:
            residues.add((-1-h)*pow(s,-1,p)%p)
        else:
            assert (1+h)%p
    return residues


def joint_screen(first, count, cutoff):
    """One bitmap shared by the six linear forms."""
    mask = bytearray([1])*count
    for p in small_primes(cutoff):
        for residue in forbidden(p):
            start = (residue-first)%p
            if start<count:
                mask[start::p] = bytes(1+(count-1-start)//p)
    return np.flatnonzero(np.frombuffer(mask,dtype=np.uint8))+first


def quick(first, count, cutoff):
    start = process_time()
    keep = joint_screen(first,count,cutoff)
    screened = process_time()
    rows = [int(j) for j in keep if all(fmpz(n).is_prime() for n in labels(int(j)))]
    elapsed = process_time()-start
    print("Joint cutoff, remaining, hits, sieve and total CPU s",
          cutoff,len(keep),len(rows),round(screened-start,5),round(elapsed,5))
    return rows


def separate(first, count):
    """Independently sieve each line to sqrt(max), keeping the earlier flags too."""
    upper = max(labels(first+count-1))
    assert min(labels(first))>max(LAST,isqrt(upper))
    primes = tuple(small_primes(isqrt(upper)))
    stages = {7:[], CUTOFF:[], primes[-1]:[]}
    for s,h in TRACKS:
        flags = bytearray([1])*count
        for p in primes:
            if s%p:
                start = -(1+h+s*first)*pow(s,-1,p)%p
                if start<count:
                    flags[start::p] = bytes(1+(count-1-start)//p)
            else:
                assert (1+h)%p
            if p in stages:
                stages[p].append(np.frombuffer(flags,dtype=np.uint8).copy())
    return {p:np.array(lines) for p,lines in stages.items()}


def compare(eligible, picks, target, label):
    def totals(values):
        return values.reshape(-1,BLOCK).sum(axis=1,dtype=np.int64)
    score = Score()
    score.add(totals(eligible),totals(eligible & picks),totals(eligible & target),
              totals(eligible & picks & target))
    score.report(label)
    return score


def holdout():
    assert FIRST+COUNT-1==2**23
    assert min(labels(FIRST))>LAST
    for p in small_primes(13):
        print("Prime and rejected rows",p,sorted(forbidden(p)))
    print("Complete-period allowed fractions",[(cutoff,prod(1-len(forbidden(p))/p
          for p in small_primes(cutoff))) for cutoff in (7,CUTOFF)])
    quick_hits = quick(FIRST,COUNT,CUTOFF)
    start = process_time()
    stages = separate(FIRST,COUNT)
    print("Six independent lines CPU s",round(process_time()-start,5))
    truth = stages[max(stages)]
    for p,lines in stages.items():
        rows = np.flatnonzero(lines.all(axis=0))+FIRST
        print("Cutoff, six survivors",p,len(rows))
        if p<=CUTOFF:
            assert np.array_equal(rows,joint_screen(FIRST,COUNT,p))
    assert rows.tolist()==quick_hits
    assert len(set().union(*(labels(j) for j in quick_hits)))==6*len(quick_hits)
    print("All six, sorted j",quick_hits)
    print("Digest u32le",sha256(rows.astype("<u4").tobytes()).hexdigest())
    target = truth[CENTER].astype(bool)
    neighbors = truth.sum(axis=0)-truth[CENTER]
    for threshold in (1,3,5):
        picks = neighbors>=threshold
        compare(np.ones(COUNT,bool),picks,target,f"At least {threshold}, raw")
        compare(stages[CUTOFF][CENTER].astype(bool),picks,target,f"At least {threshold}, screened")
    return quick_hits


def replication():
    """Test only the strongest five-neighbor prediction on the next 30 windows."""
    bottom = 2**23+1
    top = 2**27
    primes = tuple(small_primes(isqrt(max(labels(top)))))
    assert min(labels(bottom))>primes[-1]
    stride,_ = TRACKS[CENTER]
    # Each target progression has a single struck residue per odd prime.
    strikes = [(p,-pow(stride,-1,p)%p) for p in primes if p>2]
    score = Score()
    kept = total = 0
    digest = sha256()
    for first in range(bottom,top+1,COUNT):
        candidates = joint_screen(first,COUNT,CUTOFF)
        kept += len(candidates)
        picks = np.zeros(COUNT,bool)
        for pos in candidates.tolist():
            row = labels(pos)
            if all(fmpz(n).is_prime() for i,n in enumerate(row) if i!=CENTER):
                picks[pos-first] = True
        target = bytearray([1])*COUNT
        for p,r in strikes:
            start = (r-first)%p
            if start<COUNT:
                target[start::p] = bytes(1+(COUNT-1-start)//p)
            if p==CUTOFF:
                eligible = np.frombuffer(target,dtype=np.uint8).astype(bool)
        target = np.frombuffer(target,dtype=np.uint8).astype(bool)
        assert not np.any(picks & ~eligible)
        actual = np.flatnonzero(picks & target)+first
        assert all(fmpz(1+stride*int(j)).is_prime() for j in actual)
        digest.update(actual.astype("<u4").tobytes())
        score.add(*(v.reshape(-1,BLOCK).sum(axis=1,dtype=np.int64)
                    for v in (eligible,picks,target,picks & target)))
        total += COUNT
    assert total==top-bottom+1
    print("Replication rows, joint survivors, u32le digest",total,kept,digest.hexdigest())
    score.report("Replication, all five after screening target")
    return score


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    viewer()
    holdout()
    replication()
