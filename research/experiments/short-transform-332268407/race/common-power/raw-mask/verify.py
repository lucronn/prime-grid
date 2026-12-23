"""Rebuild both full bitmaps in disjoint blocks with forward powers and byte slices."""
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def primes_to(limit):
    composite = bytearray(limit+1)
    for i in range(2,isqrt(limit)+1):
        if not composite[i]:
            composite[i*i::i] = bytes([1])*(1+(limit-i*i)//i)
    return [p for p in range(3,limit+1,2) if not composite[p]]


def verify():
    recorded = json.loads((HERE/"result.json").read_bytes())
    full = recorded["full"]
    m, size, limit = full["m"], 1<<full["width"], full["bound"]
    if (m,size,limit,full["unproved"]) != (332192808,1<<27,65536,0):
        raise ValueError("different sieve design")
    # A prime which divides N once rules out a raw hit if N/p is nonsquare.
    # With no undecided square checks in the original calculation, the
    # possible bitmap must equal the one with every exact first power removed.
    roots = []
    for p in primes_to(limit):
        square = p*p
        power = pow(2,m,square)
        root = -(1+power)*pow(2*power,-1,square) % square
        if (1+(2*root+1)*power)%square:
            raise ArithmeticError("wrong modular root")
        roots.append((p,square,root))
    block = 1<<22
    hashes = {key:sha256() for key in ("possible","rough")}
    totals = {key:0 for key in hashes}
    for first in range(0,size,block):
        raw = bytearray([1])*block
        rough = raw.copy()
        for p,square,root in roots:
            start = (root-first)%p
            lifted = (root-first)%square
            saved = raw[lifted::square]
            removed = bytes(1+(block-1-start)//p)
            raw[start::p] = removed
            raw[lifted::square] = saved
            rough[start::p] = removed
        for key,row in (("possible",raw),("rough",rough)):
            totals[key] += row.count(1)
            packed = np.packbits(np.frombuffer(row,dtype=np.uint8),bitorder="little")
            hashes[key].update(packed)
    for key in hashes:
        if totals[key] != full[key]["kept"] or hashes[key].hexdigest()!=full[key]["sha256"]:
            raise ArithmeticError("different bitmap for "+key)
    print(size, "positions per mask matched", totals)


if __name__ == "__main__":
    verify()
