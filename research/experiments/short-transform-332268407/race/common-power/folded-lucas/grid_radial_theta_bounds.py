"""Check the probability, noise and parity-query budget for the adjusted grid."""
from flint import arb, ctx
import numpy as np

from grid_radial_common_budget import WIDTH
from grid_radial_common_density import BATCHES, N
from grid_radial_multinomial_oscillation import UPPER, finite_sums
from grid_radial_order_tree import BITS, HEIGHT, LEAVES
from grid_radial_seed_bounds import discrepancy, step_distribution
from grid_radial_theta import END, PERIOD
from grid_radial_walk_bounds import spectrum

TWO = arb(2)
L_BITS = N-UPPER+3
DET_BITS = 2**27


def sizes():
    # X=2^N, q<2^UPPER. R' loses <q*P_65536, and K=ceil(X/(2q)).
    assert HEIGHT==N+44 and UPPER==BITS*LEAVES
    assert 3*LEAVES*(BITS-1)>HEIGHT
    assert END==2**18 and PERIOD.bit_length()==377_192
    assert 2*UPPER+94_027<N-100 and N-UPPER>100
    # 4L is within 3 of R'. All positive shifts in k units are <2^377300.
    assert 2+35+64+PERIOD.bit_length()+1<377_300
    assert 377_300+100<N-UPPER-1
    assert 2**8+1<2**9
    assert 255-1>2**(L_BITS-N+UPPER+3)
    assert arb(1)+arb("2.1")/254<arb("1.01")
    assert L_BITS-377_300>100_000_000
    assert (UPPER+PERIOD.bit_length()+3*35+64+8)<DET_BITS
    assert N*TWO.log()>100_000_000*arb(10).log()
    assert HEIGHT*TWO.log()<100_000_014*arb(10).log()


def rough_squares():
    """Upper bound on sum 1/s² for s>1 all of whose primes exceed END."""
    stop = 1<<24
    flags = np.ones(stop//2,dtype=np.bool_)
    flags[0] = False
    for p in range(3,4096,2):
        if flags[p//2]:
            flags[p*p//2::p] = False
    primes = (2*np.flatnonzero(flags[END//2:])+END+1).astype(np.uint64)
    total = int((np.uint64(1<<63)//(primes*primes)).sum())
    assert (len(primes),total)==(1_054_871,2_591_531_442_431)
    # Midpoint integral bounds the tail over odd numbers.
    prime_sum = arb(total+len(primes))/2**63+arb(1)/(2*(stop-1))
    rough = prime_sum/(1-prime_sum)
    assert rough<arb("3.10777e-7")
    print("Prime and rough reciprocal-square sums upper",prime_sum,rough)
    return rough


def collision():
    # E[prod p/(p-1)] from the single jitter z. No independent-prime assumption.
    factor = (arb(1)/END).exp()*(1+(1+DET_BITS*TWO.log())/2**64)
    assert factor<arb("1.000003815")
    print("Extra expected collision factor upper",factor)
    return factor


def mean_and_pair(single, pairs):
    w = (N-1)*TWO.log()
    v = HEIGHT*TWO.log()
    assert w>max(arb(8*10**9).log(),arb("0.03")*arb(8).sqrt()*arb(8).log()**3)
    assert 2*TWO**(44-100)/254<TWO**-60
    ratio = 1+TWO**-492
    assert 2*LEAVES/(TWO**511-1)<TWO**-492
    mu = single*(1-TWO**-60-arb("1.01")*4/(160*w))*(1-TWO**-100_000_000)/v
    exponent = arb("0.49999")
    log_z = exponent*L_BITS*TWO.log()
    rounding = WIDTH**2*(1+v)**2*TWO**((2*exponent-1)*L_BITS)
    same = 2*pairs*collision()*ratio**2/log_z**2+rounding
    assert rounding<TWO**-4300
    assert mu>arb("0.01557925017") and same<arb("0.005749159")
    print("Mean lower, ordered pair upper, log2 rounding upper",mu,same,rounding.log()/TWO.log())
    return mu-same/2


def noise(single):
    ratio = 1+TWO**-492
    # For s<=2^80, count primes p=n/s² over each arithmetic progression in h.
    small = 2*BATCHES*single*ratio*(rough_squares()+TWO**(80-L_BITS))
    small /= (L_BITS-160)*TWO.log()
    tail = BATCHES*WIDTH*(TWO**-80+TWO**(HEIGHT//2-L_BITS))
    result = small+tail
    assert result<arb("9.015e-7")
    print("Composite-mark probability upper, small and large s",result,small,tail)
    return result


def main():
    sizes()
    alpha = arb("0.85")
    bad = step_distribution(alpha)+discrepancy(alpha)
    rate = spectrum()
    single,pairs,_ = finite_sums()
    hit = mean_and_pair(single,pairs)
    assert hit>arb("0.01270467")
    false_marks = noise(single)
    miss = (1-hit)*(1-(1-rate)*hit)**(BATCHES-1)
    existence = (1-bad)*(1-miss)
    assert existence>arb("0.54739524")
    print("Per row and whole experiment lower",hit,existence)
    base_loss = 2*LEAVES*TWO**-511 + 2*TWO**-N
    assert base_loss<TWO**-492
    for bits in (4,10):
        # Start with independent random masks. One odd reading permits bisection.
        success = (existence-false_marks)*(1-TWO**-bits)-base_loss
        assert success>arb("0.513")
        print("Max bits with saved, arbitrary masks, fresh success lower",bits+24,bits+26,success)
    short = (1-bad)*(1-(1-hit)*(1-(1-rate)*hit)**54)
    budget = (short-false_marks)*(1-TWO**-7)-base_loss
    assert short>arb("0.5050178") and budget>arb("0.501")
    print("First 55 rows, presence and 7 plus 26 reads",short,budget)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    main()
