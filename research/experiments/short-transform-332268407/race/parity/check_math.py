"""Independent checks of the parity identity, CRT lift, and GPU lane map."""
import json
from math import erfc, sqrt
from random import Random

P = 332268407
N = 1 << 23
M31 = (1<<31)-1
M61 = (1<<61)-1


def lift(c, a, b):
    u = c % a
    v = ((c-u)*pow(a,-1,b)) % b
    if 2*v>b:
        v -= b
    if (v ^ u ^ c) & 1:
        v += b if v < 0 else -b
    return v*a+u


def verify():
    # Exhaust two smaller CRT systems on their entire enlarged open range.
    for a,b in [(7,31),(31,127)]:
        for c in range(1-a*b,a*b):
            assert lift(c,a,b)==c
    rng = Random(900623)
    modulus = M31*M61
    for i in range(10000):
        c = rng.randrange(1-modulus,modulus)
        assert lift(c,M31,M61)==c
    for c in (1-modulus,-(modulus//2),0,1,modulus//2,modulus-1):
        assert lift(c,M31,M61)==c
    # No claim that the lift decodes a second wrap.
    assert lift(modulus+1,M31,M61)!=modulus+1
    checked = 0
    for n in (8,16,32,64):
        for p in range(39*n+1,40*n,2):
            x = [rng.randrange(-2**38,2**38) for _ in range(n)]
            e = [(i*p+n-1)//n for i in range(n)]
            c = [0]*n
            for i,a in enumerate(x):
                for j,b in enumerate(x):
                    wrap,k = divmod(i+j,n)
                    shift = e[i]+e[j]-e[k]-p*wrap
                    assert shift in (0,1)
                    c[k] += (a*b)<<shift
            for k,v in enumerate(c):
                d = k//2
                src = d+n//2 if -d*p%n >= n//2 else d
                assert v%2==(0 if k%2 else x[src]%2)
                checked += 1
    return checked


def check_packing():
    # Recover the physical lane and bit from the selected input digit
    # using ordinary integer division. Check shader indexing separately.
    width, height, lanes = 512, 8192, 64
    seen = set()
    for col in range(width):
        for row in (0,1,2,255,256,4095,4096,8190,8191):
            d = col*height+row
            e = (d*P+N-1)//N
            doubled = (2*d*P+N-1)//N
            src = d if 2*e==doubled else d+N//2
            assert 2*((src*P+N-1)//N) == doubled+(src>=N//2)*P
            x,y = divmod(src//2,height)
            slot = y*lanes+x%lanes
            bit = 2*(x//lanes)+src%2
            upper = ((-d*P)&(N//2))!=0
            assert slot==((col&1)*(height//2)+(row>>1))*lanes+(col>>1)%lanes
            assert bit==2*(col//(2*lanes))+(row&1)+upper*8
            assert (slot,bit) not in seen
            seen.add((slot,bit))
    return len(seen)


def estimate(square):
    # For centered independent digits, E[(x_i 2^d_i)^2] is
    # 2^(2p/N+2d_(i+1))/12.  Integrate the normal tail over d_k.
    # t=(d_k-2p/N) mod 1. d_(i+1)+d_(k-i+1) is t or 1+t.
    # Off-diagonal terms in a square come in identical pairs.
    bins = 32768
    samples = []
    for j in range(bins):
        d = (j+0.5)/bins
        t = (d-2*P/N)%1
        sigma = 2**(2*P/N-d+t)*sqrt((4-3*t)*N*(2 if square else 1))/12
        samples.append(M31*M61/(2*sigma))
    def tail(scale):
        return N*sum(erfc(z*scale/sqrt(2)) for z in samples)/bins
    return dict(minimum_sigma=min(samples),raw_per_operation=tail(1),
                guarded_range_tail=tail(1.875 if square else 0.9375),
                after_parity_per_square=tail(2) if square else None)


if __name__=="__main__":
    print(json.dumps(dict(small_coefficients=verify(),packing=check_packing(),squares=estimate(True),
                          products=estimate(False)),indent=2))
