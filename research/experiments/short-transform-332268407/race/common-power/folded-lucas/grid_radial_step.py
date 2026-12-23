"""Build or replay the shared 216,697-factor step, storing the short proofs."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
from random import SystemRandom
from time import process_time

from flint import ctx, fmpz

from grid_circle_certified import discriminant_allows_prime
from grid_radial_order_tree import BITS, HEIGHT, LEAVES
from grid_radial_seed import anchors, generate

FILE = Path(__file__).with_name("grid_radial_seed.cert")
SIZES = (4,8,22,64)
SIZE = sum(SIZES)+1


def pack(path):
    flags = sum(int(linked) << i for i,(_,linked) in enumerate(path))
    values = b"".join(n.to_bytes(width,"big") for (n,_),width in zip(path,SIZES,strict=True))
    return bytes([flags])+values


def check(record, seeds):
    """Reconstruct one chain, rechecking the Fermat and gcd conditions separately."""
    if len(record) != SIZE or record[0] & ~14:
        raise ValueError("Malformed proof")
    flags = record[0]
    start = 1
    for i,width in enumerate(SIZES):
        n = int.from_bytes(record[start:start+width],"big")
        start += width
        if n.bit_length() != (29,60,176,512)[i]:
            raise ValueError("Wrong bit width")
        modulus = fmpz(n)
        if i == 0:
            if n not in seeds:
                raise ValueError("Unknown viewer seed")
        elif flags & (1 << i):
            h,rem = divmod(n-1,child)
            if rem or n >= child**3 or not discriminant_allows_prime(h,child):
                raise ValueError("Invalid order bound or composite discriminant")
            if pow(fmpz(2),n-1,modulus) != 1 or (pow(fmpz(2),h,modulus)-1).gcd(modulus) != 1:
                raise ValueError("Invalid order witness")
        elif not modulus.is_prime():
            raise ValueError("Invalid independent prime")
        child = n
    return modulus


def build(seeds):
    rng = SystemRandom()
    stats = Counter()
    started = process_time()
    tmp = FILE.with_suffix(".pending")
    with tmp.open("xb") as out:
        for i in range(1,LEAVES+1):
            out.write(pack(generate(seeds,rng,stats)))
            if i % 25000 == 0 or i == LEAVES:
                print("Generated",i,"CPU seconds",round(process_time()-started,3))
    print("Search statistics",dict(stats))
    result = replay(tmp,seeds)
    tmp.rename(FILE)
    return result


def step_product(factors):
    if len(factors) != LEAVES or len(set(factors)) != LEAVES:
        raise ValueError("Missing or repeated final step factor")
    while len(factors) > 1:
        if len(factors) % 2:
            factors.append(fmpz(1))
        factors = [factors[i]*factors[i+1] for i in range(0,len(factors),2)]
    q = factors[0]
    assert (BITS-1)*LEAVES <= q.bit_length() <= BITS*LEAVES
    assert 3*(q.bit_length()-1) > HEIGHT
    return q


def replay(path, seeds):
    started = process_time()
    seeds = set(seeds)
    digest = sha256()
    supported = Counter()
    used = Counter()
    factors = []
    with path.open("rb") as stream:
        for _ in range(LEAVES):
            record = stream.read(SIZE)
            factors.append(check(record,seeds))
            supported[record[0]] += 1
            used[int.from_bytes(record[1:5],"big")] += 1
            digest.update(record)
        if stream.read(1):
            raise ValueError("Unexpected trailing data")
    q = step_product(factors)
    print("Verified factors, root count, flag counts, step bits, CPU seconds",
          LEAVES,len(used),supported,q.bit_length(),process_time()-started)
    print("Certificate SHA256",digest.hexdigest())
    return q


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    pixels = anchors()
    if FILE.exists():
        replay(FILE,pixels)
    else:
        build(pixels)
