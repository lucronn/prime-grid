"""Replay the viewer's ordering and bound how many cells can change."""
from collections import Counter, defaultdict
from itertools import product
from json import loads
from pathlib import Path

from prime_thirteen_bows import table

ROOT = Path(__file__).parent


def layouts():
    source = (ROOT/"prime_thirteen_bows.html").read_text()
    data = loads(source.split('id="layouts">')[1].split("</script>")[0])
    layers = [{int(k):tuple(d) for k,d in layer.items()} for layer in data["curves"]]
    for fourth, front, back in data["groups"]:
        for left, right in product(front, back):
            ids = (*left, fourth, *right)
            yield tuple(row[k] for row,k in zip(layers,ids,strict=True))


def fresh(t):
    b = abs(sum(d[7+j]-d[5-j] for j,d in enumerate(t)))
    assert b%13==0 and all(sum(d)%13==0 for d in t)
    extra = {b//13, *(sum(d)//13 for d in t)}
    return len(extra-{0}-set(d[6] for d in t))==7


def differences(a,b):
    return tuple(sum(x!=y for x,y in zip(d,e)) for d,e in zip(a,b))


def relative_to_first(rows, ref):
    count = maximum = ties = 0
    first = None
    for key,t in rows:
        changed = differences(t,ref)
        if changed[0]!=13:
            continue
        count += 1
        cells = 2*sum(changed)
        if cells>maximum:
            maximum, first, ties = cells, key, 0
        ties += cells==maximum
    print("Both adjacent columns replaced, most changed, first, ties", count, maximum, first, ties)
    return count, maximum, first


def pair_bound(rows):
    # At each variable pair position index all tables with the same offset.
    by_position = defaultdict(lambda:defaultdict(int))
    for j in range(6):
        partition = defaultdict(int)
        for n,(_,t) in enumerate(rows):
            partition[t[j]] |= 1<<n
        for d,bits in partition.items():
            for i,v in enumerate(d):
                by_position[j,i][v] |= bits
    keys = sorted((k for k,v in by_position.items() if len(v)>1),
                  key=lambda k:len(by_position[k]))
    assert len(keys)==73
    hits = [0,0,0]
    example = None
    for n,(key,t) in enumerate(rows):
        # At most zero, one and two matching pairs so far. Use only earlier
        # indices so every unordered pair can be counted exactly once.
        zero = one = two = (1<<n)-1
        for j,i in keys:
            equal = by_position[j,i][t[j][i]]
            two = (two & ~equal) | one
            one = (one & ~equal) | zero
            zero &= ~equal
            if not two:
                break
        if two and example is None:
            example = rows[(two & -two).bit_length()-1][0],key
        for slot,mask in enumerate((zero,one,two)):
            hits[slot] += mask.bit_count()
    print("Fresh subset, at most 0, 1, 2 further matched pairs",hits,example)
    return hits, example


def verify(t, u, expected):
    # Rebuild the actual table, verify every entry by trial division, then
    # compare values in fixed positions independently of the distance code.
    a,b = table(t),table(u)
    same = [(i+1,j+1) for i in range(13) for j in range(13) if a[i][j]==b[i][j]]
    print("Shared outside center", [(i,j) for i,j in same if j!=7])
    assert len(same)==169-expected and 2*sum(differences(t,u))==expected
    for j in (5,7):
        assert sum(row[j] for row in a)==sum(row[j] for row in b)==13*(15113803+(j-6)*3366)
    if expected==132:
        for j in (5,7):
            assert {row[j] for row in a}.isdisjoint(row[j] for row in b)


def main():
    values = list(layouts())
    assert len(values)==len(set(values))==123283
    pairs = Counter((t[2][6],t[5][4],t[5][8]) for t in values)
    print("Three variable offsets",pairs)
    core = (5856,6504,6936)
    assert all(sum(x==y for x,y in zip(v,core))>=2 for v in pairs)
    assert all(sum(t[0])==43758 and t[0][6]>=4710 for t in values)
    fresh_rows = [(k,t) for k,t in enumerate(values,1) if fresh(t)]
    assert len(fresh_rows)==18895
    assert relative_to_first(enumerate(values,1),values[0])==(14619,138,9120)
    assert relative_to_first(fresh_rows,values[0])==(847,132,9139)
    assert pair_bound(fresh_rows)==([0,0,635],(36561,55639))
    for a,b,changed in [(1,9139,132),(36643,40656,144),(36561,55639,142)]:
        print("Compare",a,b,changed)
        left,right = values[a-1],values[b-1]
        if changed!=144:
            assert fresh(left) and fresh(right)
        verify(left,right,changed)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
