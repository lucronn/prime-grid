"""Reschedule the staged 142-epoch square by changing only tile addresses."""

from collections import defaultdict
from hashlib import sha256
from struct import pack

from gfn_discovery_shift_order import half_field, schedule
from gfn_family_column_slots import LOW, SELECT, SLOTS, assign, audit_epoch, restore
from gfn_family_column_waves import traffic
from gfn_family_four_handoff import MIB, TILES, epochs
from gfn_family_four_sweep import HALVES, gaps


def unassigned(control, mode):
    """Prioritize the wrap addresses, then the next tile within each pool."""
    pools = defaultdict(list)
    for e,row in enumerate(control):
        for b,word in enumerate(row):
            action = word & 3
            if not action:
                continue
            job = half_field(word)
            tile,part = divmod(job,HALVES)
            field,half = divmod(part,2)
            key = {"half":part,"field":field,"all":0}[mode]
            release = -1 if action==2 and tile==TILES-1 and half==1 else tile
            pools[action,key].append(((e,b),(release,half,field),word & LOW))
    trial = [row[:] for row in control]
    for group in pools.values():
        for (loc,_,_),(_,_,job) in zip(group,sorted(group,key=lambda item:item[1]),strict=True):
            e,b = loc
            trial[e][b] = (control[e][b] & ~LOW) | job
    assert schedule(trial)[0]==schedule(control)[0]
    return trial


def select(row):
    return [w | (SLOTS[b].index(w>>4 & 15)<<2) if w & 3 else w
            for b,w in enumerate(row)]


def fifo(control, mode):
    trial = unassigned(control,mode)
    if mode=="all":
        # Within each epoch use the existing two-bank augmenting-path matcher.
        staged = []
        try:
            for row in trial:
                staged.append(assign(row))
        except AssertionError as error:
            if str(error)!="no matching":
                raise
            print("First impossible epoch",len(staged))
            return None
    else:
        staged = [select(row) for row in trial]
    result = [audit_epoch(old,new) for old,new in zip(trial,staged,strict=True)]
    assert schedule(result)[0]==schedule(control)[0]
    return staged


def packed(staged):
    tags = [a[0] | ((a[1] if len(a)>1 else 15)<<4) for a in SLOTS]
    payload = b"".join(pack("<143I36x",*row) for row in zip(*staged,tags,strict=True))
    assert restore(payload)==staged
    return payload


def image(staged):
    return sha256(packed(staged)).hexdigest()


def guarantees(clean):
    sides = list(gaps(clean))
    return [sum(n for side in sides for (work,aux),n in side.items()
                if work+extra*aux <= cap) for extra in (0,1) for cap in (3*MIB,7*MIB//2,4*MIB)]


def study():
    control = epochs()
    ref = guarantees(control)
    costs = traffic(control)
    print("Original guaranteed halves and phase then striped traffic sectors",ref,costs)
    for mode in ("half","field","all"):
        staged = fifo(control,mode)
        if staged is None:
            print(mode,"fails two-bank assignment")
            relaxed = unassigned(control,mode)
            print("Ignoring banks, guaranteed and sectors",guarantees(relaxed),traffic(relaxed))
            continue
        trial = [[word & ~SELECT for word in row] for row in staged]
        changes = [x^y for a,b in zip(control,trial,strict=True) for x,y in zip(a,b,strict=True)]
        assert all((v & (0xff000000|3))==0 for v in changes)
        print(mode,"changed addresses",sum(bool(x) for x in changes),image(staged))
        kept = guarantees(trial)
        prices = traffic(staged)
        us = [(a-b)/10000 for a,b in zip(costs,prices,strict=True)]
        print("Guaranteed, savings us",kept,us)
        print("Qualifies for further testing",min(us)>=0 and max(us)>0 and kept[5]>ref[5])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable address checks")
    study()
