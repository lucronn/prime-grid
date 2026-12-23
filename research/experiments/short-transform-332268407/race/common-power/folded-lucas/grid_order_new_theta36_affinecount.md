# A four-direction overlap check for the affine prime search

The [independent screened draws](grid_order_new_theta36_screenyield.md)
admit an exact analogue of the [sixfold count](grid_order_new_theta36_chunkalt.md).
One **207-bit weighted sum** over a complete half-period at each of the
4,759,883 positions and one final proof suffice for a success bound above
**50.0000013304%**, conditional on exact computation. Each half-period
contains at least \(2^{332192809}\) centers.

Truncation loses the signal. Even given **all four directions** through
the visualizer's 536,838,145 values for free, the probability of seeing
any of these overlap events anywhere in the sample is below **1.208%**.
Selecting candidates from these overlap patterns still requires the
full count of 4,759,883 potential primality decisions for 50% success.
This concerns a specific new coprimality overlay on the grid. Its
pixels differ from the ordinary prime colors.
[Interval arithmetic and reduced replay](grid_order_new_theta36_affinecount.py)

## What the count measures

For an odd label \(n>1\), take any step d coprime to n. In the cyclic
row of residues modulo n, mark x if
\[
 \gcd(x,n)=1,\qquad \gcd(x-d,n)>1,\qquad \gcd(x+d,n)>1 .
\]
For \(n\) screened through \(Y=150000000\), all four steps
\(1,32766,32767,32768\) qualify. These are the horizontal, diagonal,
vertical and opposite diagonal strides of the mirrored viewer.

Put \(U_j=\prod_{p^a\parallel n}p^{a-1}(p-j)\). The three offsets
are distinct modulo each p. Counting x coprime at the center,
subtracting both center-neighbor counts and adding the all-three count
gives \(U_1-2U_2+U_3\) by CRT. Reflection pairs the marks and skips
the unmarked origin. Let \(S_d(n)\) count marked centers from 1
through \((n-1)/2\). Then
\[
 2S_d(n)=U_1-2U_2+U_3,\qquad
 1+S_d(n)\equiv[n\ \text{is a prime power}]\pmod 2 .
\]
For a prime power the total is zero. When at least two distinct primes
divide n, \(4\mid U_1,U_3\) and \(U_2\) is odd, so the total is two
modulo four. The four complete counts agree identically.

## The full weighted sum

Set \(N=332192810,\ X=2^N,\ K=\lceil X/q\rceil,\ M=4759883\).
Use the screened independent sampler with \(n_i=1+qh_i\),
\(K\le h_i<2K\), including its random q, proof and abort rules.
Tag each position \(1\le i\le M\) by its 23 binary digits interpreted
as a nonzero element \(a_i\) in the polynomial basis of
\(\mathbf F_2[z]/(z^{23}+z^5+1)\). Use the nine-component tag
\(w_i=(a_i,a_i^3,\ldots,a_i^{17})\). For any one of the four steps
compute
\[
             W=\sum_{i=1}^M w_i(1+S_d(n_i)).
\]
Equivalently start with the XOR of all tags and XOR a tag for each
marked center. This permits repeated labels at different positions.

Use the [sparse binary decoder](grid_record_ternary_sparse.md#deterministic-recovery-of-up-to-eight-marks)
with capacity nine. Squaring gives all even power sums through 18.
For t distinct hit positions, the leading t-square block of
\((s_{i+j+1})_{0\le i,j<9}\) equals the Vandermonde matrix of the
addresses times their diagonal matrix times the transposed Vandermonde.
It is invertible, and every larger block is singular. With t taken as
the largest nonsingular leading size, solve
\[
 s_{i+t+1}+\sum_{j=0}^{t-1}c_j s_{i+j+1}=0,\qquad 0\le i<t.
\]
The roots of \(z^t+\sum_{j<t}c_jz^j\) give the addresses. Reject
invalid roots, a tag mismatch or an empty answer. Use one fresh
[order and discriminant proof](grid_order_new_theta36_reuse.md)
at the smallest returned position. Beyond nine hits the decoder
can lose positions. A deterministic encoding of every support of
size at most nine needs at least
\(\lceil\log_2\sum_{j=0}^9\binom Mj\rceil=182\) bits.

Use the [prime probability bounds](grid_order_new_theta36_screenyield.md#main-prime-probability)
\(p_-,p_+\) conditional on good q. Each h has mass less than \(35/K\).
Over all positions, any proper power costs at most
\[
   35M(N+1)2^{(N+2)/2}/K < 2^{-55000000}
\]
by \(n_i<3X\) and \(K>2^{221243946}\). Ten prime occurrences cost
at most \(\binom M{10}p_+^{10}<7.055\cdot10^{-9}\) by independence.
The lower bound including the prior setup and witness charges is
\[
 1-(1-p_-)^M-2^{-41}-2^{-55000000}
   -\binom M{10}p_+^{10}>0.500000013304 .
\]

## How little of the signal appears in a short scan

Take a prefix \(1\le x\le L\) with \(d<L\) and
\(L+d<\min(Y^2,2^{54})\). Define \(u(m)=1/p\) when \(m>0\) has
a prime divisor \(p>Y\), and zero otherwise. There is at most one
such prime in range. At \(x=d\) the other neighbor \(2d\) is a unit,
so the mark is impossible. At other x a mark requires distinct primes
above Y at \(|x-d|\) and \(x+d\), since a shared prime would divide
\(2d\). For fixed distinct such primes p,r the probability that both
divide the label is at most \((1+2^{-99})/(pr)\).
Indeed, with \(P=\prod_{p\le Y}p\), counting allowed h over complete
periods modulo \(Ppr\) and P gives the exact ratio \(1/(pr)\).
Endpoint errors are at most one period of allowed choices in each count.
Here \(P<2^{216442000},\ pr<2^{108},\ K>2^{221243946}\), and q is
coprime to all primes in these moduli.

Use \(2ab\le a^2+b^2\). As \(u(m)=0\) for \(m\le d\),
\[
 \sum_{x=1}^L u(|x-d|)u(x+d)
 \le \tfrac12\left(\sum_{m\le L-d}u(m)^2+
                           \sum_{m\le L+d}u(m)^2\right)
 \le L\sum_{p>Y}p^{-3}.
\]
With \(\epsilon=0.05/\log^2 Y\), the [explicit theta estimate](grid_reciprocal_wide.md)
gives \((1-\epsilon)t\le\theta(t)\le(1+\epsilon)t\) for \(t\ge Y\).
Partial summation yields
\[
 \sum_{p>Y}p^{-3}
 \le \frac{-\theta(Y)/Y^3+3\int_Y^\infty\theta(t)t^{-4}dt}{\log Y}
 \le \frac{1+5\epsilon}{2Y^2\log Y}.
\]
For b directions a union bound gives
\(\delta=bL(1+2^{-99})(1+5\epsilon)/(2Y^2\log Y)\)
as an upper bound for a nonempty prefix on one label.

Every prime has an empty prefix. Conditional on q and all prefix
patterns, independent positions with empty prefixes therefore have
prime probability at most \(p_+/(1-\delta)\) and the others have
probability zero. For a search choosing positions by these patterns,
past exact primality decisions and independent randomness, the chance
of success with at most t decisions is bounded by
\[
            1-\left(1-\frac{p_+}{1-\delta}\right)^t+2^{-41}.
\]
This allows viewing every individual mark for free. Using other
information about the sampled h values requires a separate argument.

| Directions | Centers per direction per label | Upper bound for \(M\delta\) | Necessary decision budget |
|---:|---:|---:|---:|
| 4 | 536,838,145 | 0.012074 | 4,759,883 |
| 4 | \(2^{34}\) | 0.38638 | 4,759,883 |
| 1 | \(2^{36}\) | 0.38638 | 4,759,883 |
| 1 | \(2^{40}\) | 6.182 | 4,759,877 |
| 4 | \(2^{40}\) | 24.728 | 4,759,858 |

## Reduced replay

The [viewer](<../../../../../../Explore Prime Grid.html>)
supplied the four strides, both coordinate maps and independent
trial-prime classifications. For prime q from 17 through 83, take
\(K=\lceil2048/q\rceil\), screen through five and require all four
strides coprime to the label. The 192 positions included 112 prime
occurrences and four proper prime powers. All four counts agreed with
the reference on 1,180,368 half-period cells. The decoder recovered
the entire support in each of 29 batches and 120 planted tests with
zero through nine marks spanning the full address range. Of 27
nominations, two were proper powers and one prime missed its witness.
The other 24 verified. One low-priority CPU run took 53.33 ms for
the reduced replay including reference checks and proofs. Direct
FLINT primality on those labels averaged 0.0145 ms over 100 runs.
