"""Check the sparse target over the entire four-axis family by combinatorics."""
from collections import Counter
from hashlib import sha256
from math import comb
from pathlib import Path
import gzip
import json
import sys
import struct

from verify import HERE, QUARTETS, L, S, targets, valuation, exponent, require
sys.path.insert(0,str(Path.home()/"Projects/eff-prime-search"))
from gfn_quartets import axes, candidate, SIZE

def analyze():
    report=json.loads((QUARTETS/"through44-summary.json").read_bytes())["result"]
    values=axes()
    require(values==report["axes"] and SIZE==report["total"] and report["L"]==L,"new family")
    counts=[Counter() for _ in range(5)]
    counts[0][0,1]=1
    for x in values:
        v=valuation(x)
        require(x%3 and 0<x>>v<1<<v,"bad Proth axis")
        # Each axis is included zero or one time. Descend to read
        # the counts from before this axis was considered.
        for n in range(4,0,-1):
            for (bits,u),c in counts[n-1].items():
                counts[n][bits+v,u*(x%3)%3]+=c
    totals=counts[4]
    minimum=min(bits for bits,_ in totals)
    require(minimum>=S+3 and sum(totals.values())==SIZE,"dyadic or coverage bound")
    signs={}
    for u in (1,2):
        j=exponent(S+1,1 if u==1 else -1)
        sign=-1 if j>=L else 1
        require(j%L==1787331 and (sign+u)%3==0,"wrong target")
        count=sum(c for (_,res),c in totals.items() if res==u)
        nplus=sum(x%3==1 for x in values)
        parity=sum(comb(nplus,4-k)*comb(len(values)-nplus,k) for k in range(5) if k%2==u-1)
        require(count==parity,"parity count differs")
        signs[str(sign)]=count
    # Test projections modulo the archived factor at regularly spaced
    # ranks. A match modulo q alone is insufficient for a match modulo N.
    raw=gzip.decompress((QUARTETS/"through44-factors.u32le.gz").read_bytes())
    require(len(raw)==4*SIZE and sha256(raw).hexdigest()==report["factor_sha256"],"changed factor table")
    checks=Counter()
    matches=[]
    for rank in range(0,SIZE,2048):
        t,=struct.unpack_from("<I",raw,4*rank)
        if not t:
            continue
        q=2*L*t+1
        b=candidate(values,rank)["B"]
        require(pow(b,L,q)==q-1 and pow(3,q-1,q)==1,"factor control")
        j=targets(b,S)[S+1]
        # The exponent B^L / (2L) is divisible by the small parameter 2L.
        # Reduce the exponent by dividing a residue modulo 2L(q-1).
        r,rem=divmod(pow(b,L,(2*L)*(q-1)),2*L)
        require(not rem,"power divided incorrectly")
        v=valuation(b)
        require(r==pow(b>>v,L,q-1)*pow(2,v*L-S-1,q-1)%(q-1),"exponent mismatch")
        sign=1 if b%3==2 else -1
        require(pow(b,j,q)==sign*pow(b,1787331,q)%q,"target representation")
        checks[str(sign)]+=1
        if pow(3,r,q)==pow(b,j,q):
            matches.append([rank,q])
    return dict(count=SIZE,minimum_v2=minimum,maximum_v2=max(v for v,_ in totals),
                counts_by_target_sign=signs,target_digit=1787331,
                step_reduction=S,control_stride=2048,mod_q_checks=dict(checks),
                mod_q_matches=matches,source_hash=report["factor_sha256"])

if __name__=="__main__":
    result=analyze()
    if sys.argv[1:]==["--record"]:
        with (HERE/"family.json").open("x") as f:
            json.dump(result,f,indent=2)
    require(result==json.loads((HERE/"family.json").read_bytes()),"family result differs")
    print(result)
