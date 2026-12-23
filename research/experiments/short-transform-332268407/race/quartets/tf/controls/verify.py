"""Recheck q with a primitive-root certificate and test the actual candidate."""
import json
import math
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
target = here/"cases.json"
tasks = [(2**23, 2, 1), (2**23+1, 2, 1),
         (2**32-1, -2, 1), (2**32-2, -2, 1),
         (2**32+1, 2, 2), (2**32+2, 2, 2),
         (2**35+1, 2, 1), (2**35, 2, 1)]

def proof(k, q):
    divisors = {2}
    t = k
    for p in range(2, math.isqrt(t)+1):
        if p*p > t:
            break
        if t % p == 0:
            divisors.add(p)
            while t % p == 0:
                t //= p
    if t > 1:
        divisors.add(t)
    # A unit of exact order q-1 implies phi(q)>=q-1, hence q is prime.
    for g in range(2, 500):
        if pow(g, q-1, q)==1 and all(pow(g, (q-1)//p, q)!=1 for p in divisors):
            return dict(prime_divisors=sorted(divisors), generator=g)
    raise ValueError(q)

def check(rows):
    out = []
    for k, q, d, g, j in rows:
        if q != (k << 23)+1 or not 2**46 <= q < 2**60:
            raise ValueError(q)
        if not (d & 1 and 79200457 <= d < 2**32 and d % 3 and j & 1 and 0 < j < 2**23):
            raise ValueError((d, j))
        if pow(g, k*j, q) != (d << 53) % q or pow(d << 53, 2**22, q) != q-1:
            raise ValueError((k, q, d))
        out.append(dict(k=k,q=q,d=d,g=g,j=j,**proof(k, q)))
    return out

if __name__ == "__main__":
    if target.exists():
        stored = json.loads(target.read_bytes())
        result = check([[item[key] for key in ("k","q","d","g","j")] for item in stored])
        if stored != result:
            raise ValueError("changed evidence")
    else:
        raw = subprocess.check_output([here/"roots"], text=True,
            input="".join(f"{k} {step} {n}\n" for k,step,n in tasks), timeout=10)
        result = check([list(map(int, row.split())) for row in raw.splitlines()])
        with target.open("x") as out:
            json.dump(result,out,indent=2)
    if len({item["q"] for item in result}) != sum(n for _,_,n in tasks):
        raise ValueError("incomplete")
    for row in result:
        print(row["k"],row["q"],row["d"])
