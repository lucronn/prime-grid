"""Prize-height work and success estimates for the projected two-square search."""
from hashlib import sha256
from time import process_time

from flint import arb, ctx, fmpz

from grid_affine_depth import BITS, LEAVES, N, TWO, W, primary
from grid_affine_parity import K_BITS, WIDTH
from grid_eisenstein_wheel import balanced, segments
from grid_radial_walk import FILE, SIZE, PROOF_DIGEST
from grid_reciprocal_density import tree_product


CUTOFF = 75_800_000
PREFIX = 4159
WHEEL_BITS = 109_346_497
WHEEL_PRIMES = 4_438_490
SIGNS = WHEEL_PRIMES+PREFIX
MIN_R = WHEEL_BITS-1+PREFIX*(BITS-1)
MAX_R = WHEEL_BITS+PREFIX*BITS
MAX_B = 2*WHEEL_BITS+PREFIX*BITS
TRIES = 256


def wheel():
    """Independently form P and phi(P), and compare with the FLINT primorial."""
    parts, phi_parts = [], []
    count = 0
    for block in segments(CUTOFF):
        primes = block[block > 19]
        count += len(primes)
        parts.append(tree_product(primes))
        phi_parts.append(tree_product(primes-1))
    p = balanced(parts)
    assert p*W == fmpz.primorial_ui(CUTOFF)
    assert count == WHEEL_PRIMES and p.bit_length() == WHEEL_BITS
    ratio = arb(p)/balanced(phi_parts)
    assert arb("5.52") < ratio < arb("5.54")
    print("Wheel count, bits and C(P)", count, p.bit_length(), ratio.str(16))
    return p, ratio


def saved(p):
    raw = FILE.read_bytes()
    assert sha256(raw).hexdigest() == PROOF_DIGEST
    prefix = [fmpz(int.from_bytes(raw[i-64:i], "big"))
              for i in range(SIZE, SIZE*PREFIX+1, SIZE)]
    assert len(set(prefix)) == PREFIX
    q0 = balanced(prefix)
    r = p*q0
    b = r*p
    assert MIN_R < r.bit_length() <= MAX_R and b.bit_length() <= MAX_B
    print("Saved prefix, R, B bits", q0.bit_length(), r.bit_length(), b.bit_length())


def cost(ratio):
    """Bound the list sizes and expected inspected pairs for every eligible q."""
    assert (MIN_R, MAX_R, SIGNS) == (111_471_745, 111_475_905, 4_442_649)
    assert MAX_B+26+18 < K_BITS and 3*MIN_R > N+(SIGNS+1)//2
    assert K_BITS-WHEEL_BITS > MAX_R+100
    assert (arb(108)*TWO**N).sqrt() > TWO**MAX_R
    # Number of mod R points for any unit right hand side is R times a factor F.
    # 1 / C(R) <= F <= C(R), and C(R)=C(P)C(Q).
    assert 2*LEAVES/(TWO**(BITS-1)-1) < TWO**-492
    assert ratio*(1+TWO**-492) < 6
    small = SIGNS//2
    big = SIGNS-small
    # Entries = RF 2^-k (2^small + 2^big).
    low = MIN_R-small-3
    high = MAX_R-small+4
    assert low == 109_250_418 and high == 109_254_585
    # For |x|,|y| <= sqrt(108X), at most 3 sqrt(108X)/R lifts
    # per coordinate. Given A mod P, a point passes with probability <=2/R.
    assert 2*6*9*108 < 2**14
    matches = N-2*MIN_R+14
    assert matches == 109_249_334 and matches < low
    print("Per row log2 list entry bounds, expected comparison exponent",
          low, high, matches)
    print("Largest half list log2 length and cube-root exponent", big, arb(N)/3)


def search(width, rows, ratio, density, loss, *, bitmap):
    """All moments through acceptance, with q drawn once for all rows."""
    assert width < CUTOFF and width <= WIDTH
    assert 4*W < 25_878_772_920
    z_bits = 110_621_850
    log_z = z_bits*TWO.log()
    log_x = N*TWO.log()
    epsilon = TWO**(WHEEL_BITS-K_BITS)
    j_low = 1/ratio-epsilon
    j_high = 1/ratio+epsilon
    retry = rows*(1-j_low)**TRIES
    assert retry < TWO**-68
    uncond_low = width*density*(1-TWO**-26)/log_x
    uncond_high = width*density*(1+TWO**-58)/log_x
    low = uncond_low/j_high
    high = uncond_high/j_low
    error = TWO**(2*z_bits-K_BITS)*(1+log_z)**2
    pair = 2*(density*(1+TWO**-492)/log_z)**2*ratio+error
    second = width*(width-1)*pair/j_low
    assert width**2*error/j_low < TWO**-60
    # Integer P: (3P-P(P-1))/4 <= [1 <= P <= 3].
    # Retaining the entire bitmap also permits using the second moment directly.
    selected = (3*low-second)/4
    any_prime = low**2/(high+second)
    false = width*(N+2)*TWO**(arb(N+2)/3-K_BITS)/j_low
    miss = rows*LEAVES*TWO**(1-BITS)
    total_loss = loss+retry+rows*false+miss
    assert total_loss < TWO**-52
    per_row = any_prime if bitmap else selected
    success = 1-(1-per_row)**rows-total_loss
    assert success > arb("0.50")
    print("Width, rows, first, ordered second, per-row, success lower",
          width, rows, *(v.str(15) for v in (low, second, per_row, success)))
    return success


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    density, _, _, _, _, _, loss = primary()
    p, ratio = wheel()
    saved(p)
    cost(ratio)
    search(590_000, 22, ratio, density, loss, bitmap=False)
    search(1 << 26, 13, ratio, density, loss, bitmap=True)
    print("Single-thread CPU seconds", round(process_time()-start, 3))
