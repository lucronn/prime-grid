"""Complete all 62 row multipliers using one long draw and rational shifts."""
from dataclasses import dataclass
from hashlib import sha256
from math import prod
from pathlib import Path
from random import Random, SystemRandom
from struct import iter_unpack, pack
from time import process_time

from flint import ctx, fmpz

from grid_radial_common_density import BATCHES, N
from grid_radial_screen import PERIOD, RESIDUES, choose_rows
from grid_radial_step import FILE, SIZE, step_product

DRAW = Path(__file__).with_suffix(".draw")
HALF = PERIOD//2
PROOF_DIGEST = "50b1721c80587fd0d5791c10ad9e58214ce26dd81f32aa97970e50f1491baaca"
ROW_DIGEST = "c425b43e33282274d84e0928453deed1db40864b9619d0fc46dbea219e01a1c0"


@dataclass
class Shared:
    scale: int
    start: fmpz
    span: fmpz
    corrections: list

    def multiplier(self, index):
        h,d = self.corrections[index]
        k,rem = divmod(self.start+self.span*h+d,self.scale)
        if rem:
            raise ValueError("Nonintegral multiplier")
        return k

    def coefficients(self, q, modulus):
        """All 2qk mod modulus, without forming the long k values."""
        factor = 2*(q%modulus)*pow(fmpz(self.scale),-1,modulus)%modulus
        a = (self.start%modulus)*factor%modulus
        b = (self.span%modulus)*factor%modulus
        return [(a+b*h+factor*d)%modulus for h,d in self.corrections]


def combine(low, step, length, offsets, initial, moves):
    """Clear the small denominators and account for each wrap with one division."""
    if len(offsets) != len(moves)+1 or not 0 <= initial < length:
        raise ValueError("Invalid walk dimensions")
    scale = prod(v for v,_ in moves)
    span = length*step
    whole,rest = divmod(scale*initial,length)
    # Each accumulated small numerator is less than len(moves)*scale.
    distance = min(length-rest,(len(moves)+1)*scale)
    turns = 0
    numerator = 0
    corrections = [(0,scale*offsets[0])]
    for c,(v,t) in zip(offsets[1:],moves,strict=True):
        winding = -t*pow(int(length%v),-1,v)%v
        turns += winding*(scale//v)
        numerator += t*(scale//v)
        carry = (numerator >= distance) if length > (len(moves)+1)*scale else (rest+numerator)//length
        wraps = (int(whole)+turns+int(carry))//scale
        corrections.append((turns-wraps*scale,scale*c+step*numerator))
    minimum = min(h for h,d in corrections)
    start = scale*low + step*(scale*initial + minimum*length)
    return Shared(scale,start,span,[(h-minimum,d) for h,d in corrections])


def draw_moves(length, count, rng):
    result = []
    while len(result)<count:
        v = (1<<63) | rng.getrandbits(63) | 1
        if fmpz(v).is_prime() and length%v:
            result.append((v,rng.randrange(v)))
    return result


def saved_draw(length):
    width = (length.bit_length()+7)//8
    if not DRAW.exists():
        rng = SystemRandom()
        initial = rng.randrange(int(length))
        moves = draw_moves(length,BATCHES-1,rng)
        tmp = DRAW.with_suffix(".pending")
        with tmp.open("xb") as out:
            out.write(initial.to_bytes(width,"big"))
            for v,t in moves:
                out.write(pack(">QQ",v,t))
        tmp.rename(DRAW)
    with DRAW.open("rb") as stream:
        data = stream.read(width)
        tail = stream.read()
    if len(data)!=width or len(tail)!=16*(BATCHES-1):
        raise ValueError("Incomplete walk draw")
    moves = list(iter_unpack(">QQ",tail))
    if not all(v.bit_length()==64 and t<v and fmpz(v).is_prime() and length%v for v,t in moves):
        raise ValueError("Invalid denominator or numerator")
    digest = sha256(data)
    digest.update(tail)
    print("Walk bytes and SHA256",width+len(tail),digest.hexdigest())
    return fmpz(int.from_bytes(data,"big")),moves


def saved_step():
    raw = FILE.read_bytes()
    if sha256(raw).hexdigest()!=PROOF_DIGEST or sha256(RESIDUES.read_bytes()).hexdigest()!=ROW_DIGEST:
        raise ValueError("Expected the verified grid_radial_seed draw")
    factors = [fmpz(int.from_bytes(raw[end-64:end],"big")) for end in range(SIZE,len(raw)+1,SIZE)]
    return step_product(factors)


def full_grid():
    started = process_time()
    q = saved_step()
    low = ((fmpz(1) << (N-1))-1)//q+1
    length = 2*q*((255*low)//(q*PERIOD))
    assert 0 <= 255*low - length*HALF < q*PERIOD
    rows = choose_rows()
    inverse = pow(q%HALF,-1,HALF)
    low_residue = low%HALF
    offsets = [int(((u//2)*inverse-low_residue)%HALF) for u in rows]
    initial,moves = saved_draw(length)
    print("Step, K and M bits, preparation CPU seconds",q.bit_length(),low.bit_length(),
          length.bit_length(),process_time()-started)
    shared = combine(low,HALF,length,offsets,initial,moves)
    assert shared.start>0 and shared.start < 256*low*shared.scale
    assert all(0<=h<=shared.scale and 0<=d<62*HALF*shared.scale for h,d in shared.corrections)
    # The cleared multiplier is always in the truncated interval. Check the
    # endpoints by comparing the extreme offsets in lexicographic order.
    assert shared.span>62*HALF*shared.scale
    for h,d in (min(shared.corrections),max(shared.corrections)):
        assert low*shared.scale <= shared.start+h*shared.span+d < (low+shared.span)*shared.scale
    assert shared.coefficients(q,PERIOD)==rows
    assert shared.multiplier(0)==low+HALF*initial+offsets[0]
    print("Scale, common exponent, span, largest multiplier and offset bit counts",
          shared.scale.bit_length(),shared.start.bit_length(),shared.span.bit_length(),
          max(h.bit_length() for h,d in shared.corrections),
          max(d.bit_length() for h,d in shared.corrections))
    print("All original residues recovered, total CPU seconds",process_time()-started)
    return q,shared


def controls():
    rng = Random(552219)
    checks = 0
    for length in (13,30,47,103,2048,1<<4315):
        for _ in range(10):
            low = 15319
            step = 105
            offsets = [rng.randrange(step) for _ in range(BATCHES)]
            initial = rng.randrange(length)
            moves = draw_moves(length,BATCHES-1,rng)
            shared = combine(low,step,fmpz(length),offsets,fmpz(initial),moves)
            direct = [initial]
            for v,t in moves:
                direct.append((direct[-1]+t*pow(v,-1,length))%length)
            expected = [low+c+step*z for c,z in zip(offsets,direct,strict=True)]
            assert all(shared.multiplier(i)==k for i,k in enumerate(expected))
            assert shared.coefficients(2027,fmpz(2*3*5*7*11))==[2*2027*k%2310 for k in expected]
            checks += len(expected)
    print("Direct walk and small-modulus comparisons",checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    controls()
    full_grid()
