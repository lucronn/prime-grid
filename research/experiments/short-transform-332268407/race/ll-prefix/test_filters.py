"""Exact optimum among filters using up to ten Lucas-Lehmer signs.

Keep every historical training positive, then maximize the number of
untested candidates rejected.  Use only the training histogram and the
unlabeled candidate histogram for training. The 14 later primes, the 77
explicit factor cases and the 2,083 verified PRP negatives are held out.
"""
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
SIGNS=10
SIZE=1<<SIGNS
ALL=SIZE-1

def bits(mask):
    while mask:
        bit=mask & -mask
        yield bit
        mask^=bit

def project(mask,counts):
    return {v&mask for v,n in enumerate(counts) if n}

def samples(model,group):
    return sum(n for v,n in enumerate(group) if v in model)

def train(primes,candidates):
    """Every state fixes some signs. Charge a positive leaf all candidates
    compatible with it. A leaf with no training prime is free to reject.
    """
    @lru_cache(None)
    def count(mask,pattern):
        if mask==ALL:
            return primes[pattern],candidates[pattern]
        bit=next(bits(ALL^mask))
        a,b=count(mask|bit,pattern)
        c,d=count(mask|bit,pattern|bit)
        return a+c,b+d

    @lru_cache(None)
    def best(mask,pattern,depth):
        positive,mass=count(mask,pattern)
        if not positive:
            return 0,0
        if not depth:
            return mass,0
        return min((best(mask|bit,pattern,depth-1)[0]+best(mask|bit,pattern|bit,depth-1)[0],bit)
                   for bit in bits(ALL^mask))

    def tree(mask,pattern,depth):
        _,bit=best(mask,pattern,depth)
        if not bit:
            return bool(count(mask,pattern)[0])
        return [bit.bit_length(),tree(mask|bit,pattern,depth-1),tree(mask|bit,pattern|bit,depth-1)]

    def accept(node,v):
        while type(node) is list:
            index=node[0]-1
            node=node[2] if v>>index&1 else node[1]
        return node

    results=[]
    for depth in range(SIGNS+1):
        # For a nonadaptive filter, accept precisely the projected
        # training patterns that occurred. Examine all subsets of this size.
        masks=[i for i in range(SIZE) if i.bit_count()==depth]
        def cost(mask):
            allowed=project(mask,primes)
            return sum(n for v,n in enumerate(candidates) if v&mask in allowed)
        mask=min(masks,key=cost)
        patterns=project(mask,primes)
        fixed={v for v in range(SIZE) if v&mask in patterns}
        program=tree(0,0,depth)
        adaptive={v for v in range(SIZE) if accept(program,v)}
        assert samples(adaptive,candidates)==best(0,0,depth)[0]<=samples(fixed,candidates)
        assert samples(fixed,primes)==samples(adaptive,primes)==sum(primes)
        results.append((depth,mask,fixed,adaptive,program))

    # All products of subsets of the symbols, including the identity.
    constant=[mask for mask in range(SIZE) if
              len({(mask&v).bit_count()%2 for v,n in enumerate(primes) if n})==1]
    return results,constant

def evaluate():
    raw=(HERE/"symbols.json").read_bytes()
    data=json.loads(raw)
    h=data["histograms"]
    assert not data["nonunits"] and all(sum(v)==data["counts"][k] for k,v in h.items())
    candidates=h["candidates"]
    early=h["old_primes"]
    train_only,parities=train(early,candidates)
    # Predefined cutoff. The selection here sees no held-out labels.
    cutoff=next(d for d,_,_,accepted,_ in train_only if 10*samples(accepted,candidates)<=sum(candidates))
    fixed_cut=next(d for d,_,accepted,_,_ in train_only if 10*samples(accepted,candidates)<=sum(candidates))
    def evaluate_rule(model):
        keep={name:samples(model,group) for name,group in h.items()}
        frac=keep["candidates"]/sum(candidates)
        rate=keep["new_primes"]/sum(h["new_primes"])
        return dict(retained=keep,unlabeled_rejection=1-frac,prime_recall=rate,
                    fraction_ratio=rate/frac,current_matches=data["current"]["negative"] in model)
    rows=[]
    for d,mask,fixed,adaptive,node in train_only:
        rows.append(dict(depth=d,subset=[b.bit_length() for b in bits(mask)],
                         fixed=evaluate_rule(fixed),adaptive=evaluate_rule(adaptive)))
    assert rows[0]["adaptive"]["prime_recall"]==1 and rows[10]["adaptive"]==rows[10]["fixed"]
    chosen=train_only[cutoff]
    check_primes={p:int(signature in chosen[3]) for p,signature in data["prime_signatures"].items()
                  if int(p)>=10**7}
    assert sum(check_primes.values())==rows[cutoff]["adaptive"]["retained"]["new_primes"]

    # Fit to all 48 after evaluation to bound what a universally valid
    # rule in this restricted family could do on this exact candidate list.
    all_primes=[a+b for a,b in zip(early,h["new_primes"])]
    refit,constant=train(all_primes,candidates)
    oracle=[dict(depth=d,fixed_min_kept=samples(f,candidates),adaptive_min_kept=samples(a,candidates))
            for d,mask,f,a,tree in refit]
    assert oracle[10]["adaptive_min_kept"]==sum(candidates[i] for i in project(ALL,all_primes))
    assert all(z["adaptive_min_kept"]>=w["adaptive_min_kept"] for z,w in zip(oracle,oracle[1:]))
    return dict(input_sha256=sha256(raw).hexdigest(),counts=data["counts"],
                training_constant_nonempty_products=[p for p in parities if p],
                all_constant_nonempty_products=[p for p in constant if p],
                adaptive_depth=cutoff,fixed_depth=fixed_cut,
                selected_tree=chosen[4],held_out_primes=check_primes,rows=rows,all_prime_bounds=oracle)

if __name__=="__main__":
    result=evaluate()
    if sys.argv[1:]==["--record"]:
        with (HERE/"filters.json").open("x") as f:
            json.dump(result,f,indent=2)
    assert result==json.loads((HERE/"filters.json").read_bytes())
    print("adaptive",result["adaptive_depth"],"fixed",result["fixed_depth"])
    print(*result["rows"][result["adaptive_depth"]:result["adaptive_depth"]+2],sep="\n")
    print(result["held_out_primes"],result["all_constant_nonempty_products"])
    print([r["adaptive_min_kept"] for r in result["all_prime_bounds"]])
