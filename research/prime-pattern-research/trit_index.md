# Changing the divisor index of the eight-sign test

## Protocol fixed before numerical checks

Use the [eight-sign TF25 progression](zero_queries.md)
and the previous seven-million cutoff. The input is
the surviving integer itself. Its factors may be used
for reference labels and a separately charged factoring
baseline. The aim is to reduce the work of selection
below 2.50954 s per survivor, including recovery. A
symbolic identity gets no timing credit by itself.

1. Check the proposed eight trits
   \(F_a=1*1*\chi_a\bmod3\), where \(\chi_a(d)=(a/d)\).
   Compare their product with the cube-corrected
   \(\prod_a(\mu*\chi_a)\) and the exact eight-sign rule.
   Test the full sign cube and multiplicities 1 to 36,
   including powers where the original rule differs.
   Verify ordinary convolution on the units through 4096
   and independent products on mixed prime powers.
2. Test whether one rational Dirichlet series using
   the same periodic inputs can suffice. Try a change
   of coefficient index to \(N^8\), a fourth-power
   variant and a parity-sensitive version at \(N^{12}\).
   Compare to an unchanged-index obstruction on
   squarefree inputs. Charge index changes, lifting,
   inversion, extraction and discarded positions.
3. On the existing [nine tiny blocks](torsion_controls.py)
   use the same adaptive constants and TF17 exits as
   [the quadratic controls](zero_quadratics.py). Compare
   uniform order, TF17, TF97, divisor enumeration and
   local evaluation with factorization charged. Count
   all false passes and missed primes. Include setup,
   tests through first success per block and Fibonacci
   replay. This is an exhaustive regression census.
   No training, sampling, new holdouts or target labels.
4. Try to force a large rank on the actual finite
   progression for the parity-sensitive coefficient.
   Place \(33554527 w^2\) on the diagonal of a binary
   high/low grid. Make off-diagonal entries divisible
   exactly once by a wrong-sign prime. Require the first
   slot to survive TF25 in blocks with sufficient supply.
   Check CRT swaps physically on reduced grids of widths
   1, 3 and 5. Distinguish exact digit-linear evaluation
   from approximate, nonlinear and factor-aware methods.

Reject any claimed implementation after one lost
admissible prime, a failed identity or an extraction
cost beyond the budget. Keep the uniform TF28 estimate
until an end-to-end implementation is validated.

Additional algebraic controls before execution. Test
the degree-9 shift using a finite geometric sum, plus
the prime-researcher proposal to split into groups of
four signs and extract at the square index. Check the
latter via actual binary dilation and ternary powering,
using the same multiplicity range. Test the unreduced
parity bit on a mixed-power grid. Keep this separate
from the performance of literal divisor enumeration.

## Which prime powers pass

Work over \(\mathbb F_3\) away from primes through
17. Products of series below mean Dirichlet convolution,
and \(L(\chi)_{[j]}\) replaces each index \(d\) by
\(d^j\). The local variable \(x\) counts the exponent
of \(p\). Write \(s_a=(a/p)\) for the eight signs
at \(a=-1,-2,3,5,-7,-11,13,17\), and let
\(\delta\) indicate that all eight are negative.
The [previous progression](zero_queries.md) forces
this sign vector for every prime candidate.

At a positive sign the proposed trit has local factor
\((1-x)^{-3}=(1-x^3)^{-1}\). At a negative sign
it has \((1-x)^{-1}(1-x^2)^{-1}\) with coefficient
\(\lfloor e/2\rfloor+1\). Thus a factor with a
wrong sign can survive only at a multiple of three.
For example an all-positive cube passes, while the
fourth power of an allowed prime fails. For a
uniform full block the extra cube incidence is at
most \(B\sum_{w>B}w^{-3}+B2^{110730937}/W\),
below \(1/(2B)+2^{-128}\). Here \(B=2^{25}\),
\(W>2^{220000000}\) is the number of full starts,
and the stride is a unit at possible cube factors.
This is an alternative charge for the extra cases.

There is an exact correction. Frobenius gives
\[
 F_a=\zeta_{[3]}*(\mu*\chi_a),\qquad
 (\mu*\chi_a)(p^e)=(s_a-1)s_a^{e-1}\quad(e\ge1).
\]
The **pointwise** product of these eight corrected
coefficients is 1 precisely on numbers all of whose
prime factors are allowed, and 0 otherwise. The
even number of signs cancels the remaining signs.
This interpretation still needs divisor information.

## One coefficient and a short list of characters

Put \(c=\prod_a s_a\) and \(P(x)=\prod_a(1-s_ax)\).
Then \(P(1)=\delta\) in the field. A prime-researcher
construction uses the single series
\[
 U=\zeta\prod_a L(\chi_a)^{-1}.
\]
Its local series is \(P(x)/(1-x)\), with every
coefficient of degree at least eight equal to
\(\delta\). The coefficient of \(N^8\) is the
exact all-power screen including repeated factors.
To see the cost hidden by this identity, expand the
eight inverse factors. Each contributing divisor
\(d_a\) is squarefree and divides \(N\), so every
tuple has \(\prod d_a\mid N^8\). The unrestricted
sum factors back into the eight separate Möbius
sums. This regrouping supplies no divisor list.

A shorter index uses
\(R=U L(\prod_a\chi_a)/\zeta_{[2]}\), with local
series \(P(x)(1+cx)/(1-x)\). If \(P_j=[x^j]P\)
then \(P_{8-j}=cP_j\). Pairing complementary terms
gives the subsequence at multiples of four
\[
 [x^{4e}]R_p=1,\ \delta,\ 2\delta-1,\ 2\delta,\
 2\delta,\ldots\quad(e=0,1,\ldots).
\]
At \(N^4\), \(R\zeta_{[8]}\) therefore returns the
product of \(e\delta\) over the prime powers. It
retains every prime, loses allowed multiplicities
divisible by three, and never passes a wrong sign.

For the **parity rule**, require the eight signs
only for factors of odd multiplicity. Four ways
to implement it follow. A ratio of local factors
\(1-x^j\) denotes the corresponding ratio of
inverse dilated zeta series.

* At \(N^{12}\) use \(R_p(1-x^8)/(1-x^{24})\).
  The numerator after multiplication by \(R_p\)
  has coefficients \(1,\delta,0,0,\ldots\) at
  steps of twelve. Division repeats the pair.
* At \(N^9\) use
  \(P(x)(1+x+\cdots+x^9)/(1-x^{18})\).
  The numerator has degree 17 and the required
  constant and ninth coefficients.
* At \(N^4\) use \(R_p(1-x^{16})/(1-x^{24})\),
  then square the output trit. When \(\delta=0\)
  the section in \(t=x^4\) equals
  \((1-t^2)(1-t^4)/(1-t^6)\). Its odd coefficients
  vanish and every positive even coefficient is 2.
  For \(\delta=1\) the constant is 1 and the positive
  values cycle \(1,1,2\). Squaring gives the bit.
* At \(N^2\) split the signs into two halves.
  If \(u,v\) indicate that the respective halves
  match, use
  \[
  (1+x)^u(1+x)^v/(1-x^4).
  \]
  The even-indexed coefficients are \(1,uv,1,uv,\ldots\).
  The next construction builds these local factors
  from known periodic character arrays.

For each half take the 16 Walsh characters
\(\chi_S=\prod_{a\in S}\chi_a\). In the ratio
\(D=\prod_S L(\chi_S)^{(-1)^{|S|}}\), the factors
cancel at any mismatch by toggling a positive sign.
Otherwise its local factor is \(((1+x)/(1-x))^8\).
Write \(K=D^{1/8}\), whose local factor is
\(((1+x)/(1-x))^u\). Then
\[
 T=K^{1/2}\prod_{j\ge1}K_{[2^j]}^{-1/2^{j+1}}
 \quad\Longrightarrow\quad T_p=(1+x)^u.
\]
Indeed \(A_p=(1-x)^{-u}\) satisfies
\(A_p^2=K_p(x) A_p(x^2)\) and \(T_p=K_p/A_p\).
The same proof works for any group of \(k\) signs
by using \(1/2^{k-1}\) in place of \(1/8\).
With \(b\) groups take the coefficient at \(N^b\)
of \(\zeta_{[2b]}\prod T\). The constant and leading
coefficients of the numerator give the required bit.

All fractional powers use ordinary integer exponents
modulo a sufficiently large power of three. For
\(N^b\), every required prime multiplicity is below
\(b\cdot332192809/25\) after TF25. Choose \(3^h\)
above that limit. A unit series with constant 1
raised to \(3^h\) has no positive terms below degree
\(3^h\) at any prime. Inverses use exponent \(3^h-1\)
and ternary powers use dilations. At \(b=2\) it
suffices to take \(h=16\) and \(0\le j\le24\)
in the dyadic formula. This bounds the description
length without bounding extraction time.

### Obstructions for character convolutions

For a rational product of character series and
positive dilations with \(t\) distinct nontrivial
Walsh labels, a coefficient at \(p^b\) uses only
products of at most \(b\) labels. Its Walsh support
has size at most \(\sum_{j=0}^b\binom tj\).
A nonzero response supported just on the all-negative
vector requires all 256 modes. At \(b=4\), **nine**
nontrivial labels are necessary and the four-index
construction attains nine. This also applies when
one only requires correctness on squarefree inputs
of the prescribed global signs, with no upper size
cutoff. Append two different primes of any given
wrong vector to a matching prime. Multiplicativity
forces that wrong local response to vanish.
Dirichlet's theorem supplies the primes above any
fixed sieve. This argument alone gives no finite
target-window bound.

At the original index there is a stronger restriction
even for sums of convolutions of arbitrary functions
of the eight signs. Expand each input in Walsh
characters. On squarefree \(n\), a convolution of
\(m\) characters has value \(\prod_{p\mid n}v(s(p))\)
where \(v\) is their sum. Fix one prime of the
desired vector \(h\) and a pair of distinct primes
for each other vector. Alternately sum over including
or omitting each pair, preserving the global vector.
Each term gives
\[
 v(h)\prod_{g\ne h}(1-v(g)^2).
\]
It vanishes unless \(v=\pm{\bf1}_h\). Walsh
inversion gives 128 coefficients of each sign for
either possibility. Using nonnegative copies requires
at least \(128+2\cdot128=384\) factors. The target
alternating sum is nonzero because only the singleton
passes. In the quotient retaining squarefree indices,
any series cubes to its constant cubed by Frobenius,
so rational convolution circuits on \(t\) inputs
reduce to sums of monomials of length at most \(2t\).
Thus they need at least 192 inputs in this model.
Changed indices and pointwise products escape it.
These arguments and the central fourth-power identity
came from independent prime-researcher review.

## A finite obstruction after trial division

This part concerns the parity rule above, which accepts
**all** even powers. A wrong-sign factor of multiplicity
one kills it. Write the TF25 inputs as
\(N(b,j)=N_0+A b+D j,\ D=2^{112000000}J,\ A=BD\).
Let \(P_0\) be the product of primes in \((41,B]\).
The [rank check](trit_rank.py) uses 160 trial-certified
primes \(r\) from 33,554,501 through 33,564,077,
all 5 modulo 8. They give a positive sign at \(-1\)
and have a square root of \(-1\bmod r^2\), for example
\(2^{r(r-1)/4}\).

Cut \(b=2^L y+l\) at \(L=50000000\). For a bit vector
\(\epsilon\), choose its low word by CRT with
\(l=0\bmod P_0\) and
\[
 A l=\epsilon_r(r-C)\bmod r^2,\qquad C=33554527.
\]
The product of all moduli needs at most 49,332,035
bits. On the matching diagonal require
\[
 N(b,0)=Cw^2,\qquad w=1\bmod JC,\qquad
 w^2=(-1)^{\epsilon_r}\bmod r^2.
\]
The required square of \(w\) modulo \(2^{112000000+25+L}\)
is \((N_0+Al)/C\), a unit one modulo eight. Fix one
root. On crossing to another low word each changed bit
makes the anchor \(r\) or \(-r\bmod r^2\), forcing
exact multiplicity one. All columns within a row
share the same trial mask. Diagonal anchors pass
because \(C\) is an allowed prime. These diagonals
are composites.

Require \(Cw^2\) between \(5/4\) and \(7/4\) times
\(2^{332192807}\). All crosses remain inside full
blocks since \(A2^L\) is far below either margin.
The corresponding interval of \(w\) has length
greater than \(2^{166096386}\). Even fixing the
roots above leaves at least \(2^{4087966}\)
consecutive choices of a progression parameter.
The slope is invertible at every prime of \(P_0\).

### Why the diagonal has enough survivors

First take \(w\) uniform modulo \(P_0\), conditioned
on the anchor surviving. Its unconditioned chance
of survival is \(\rho=\prod_{41<p\le B}(1-1/p)>
0.21365508\) from the [TF25 sieve](word_sigma.md).
For offset \(j\) conditional survival has probability
\[
 \prod_{p\mid P_0}
 \left(1-\frac2{p-1}\right)^{[( -Dj/C\mid p)=1]} .
\]
In this display the symbol is Legendre. For
\(0\le j<B\), at least a fraction \(1/p\) are
multiples of \(p\). The absolute character sum over
the interval is at most \(\sqrt p(1+\log p)\):
complete it by Fourier inversion, use Gauss sum
magnitude \(\sqrt p\), and pair frequencies
\(k,p-k\) with geometric sum at most \(p/(2k)\).
The average exponent is thus at most
\((1-1/p+\sqrt p(1+\log p)/B)/2\).

Apply Jensen to the logarithm of the product.
Relative to \(\log\rho\), the mean log loss is at most
\[
 \sum_{p\mid P_0}\left(
 \frac{23}{40p^2}+
 \frac{\sqrt p(1+\log p)}{B(p-3)}\right)
 \le \frac{23}{40\cdot82}+
 \frac{43(1+\log B)}{40\sqrt B}.
\]
Indeed \(-\log(1-u)\le u+u^2/(2(1-u))\) at
\(u=2/(p-1)\), and subtracting \(1/p+1/(2p^2)\)
leaves at most \((p/(p-3)-1/2)/p^2\).
For the last inequality integrate the decreasing
bounds over the disjoint intervals \([p-2,p]\).
Using \(\exp(-x)\ge1-x\), the conditional mean
exceeds **7,094,415** survivors.

To transfer this calculation to the available
interval, compare the anchor alone and each joint
event of anchor and position survival. At most three
roots are forbidden per prime. Bonferroni orders
255 and 256 bracket the ideal probability within
\(56^{256}/256!<2^{-128}\) since
\(3(1+\log B)<56\). For either truncation, endpoint
errors sum to at most
\(257(3B)^{256}/2^{4087966}\). Conditioning on
an event of probability above 0.21 and summing over
the \(B\) positions costs less than \(2^{-90}\) in
the mean. Hence a suitable high word exists for
each row, and every cross reaches the first survivor
of a valid seven-million schedule.

### Supplying the mask in advance

The raw cut allows a different mask for each row.
There is also a version where **one mask is fixed**
and the input is its remaining progression parameter.
The ideal mean argument gives a residue \(w_0\bmod P_0\)
with anchor survival and sufficient supply. Fix
\(b_0\bmod P_0\) by \(N_0+Ab_0=Cw_0^2\bmod P_0\).
Index these starts by \(b=b_0+P_0m\).
Cut \(m\) at 10,000 bits, use stride \(AP_0\) in
the low-word construction and drop the low condition
modulo \(P_0\). Require \(w=w_0\bmod P_0\) instead.
The low CRT needs only 8,320 bits. The cost of
fixing \(w_0\) fits because \(49323715+10000<L\).
Every entry now has the same full trial mask.

In both parameterizations the parity bit gives a
\(2^{160}\)-row identity matrix on the constructed
grid, and a raw trit with that support gives a
nonsingular diagonal matrix. Any exact representation
as a sum of products of high-side and low-side
functions needs at least \(2^{160}\) terms. This
also applies to linear digit states over a field.
A prime-researcher independently checked the square
construction and tightened the log estimate. The
bound does not address approximation on typical
inputs, arbitrary nonlinear algorithms, the stricter
all-power rule, or digit cuts taken after explicitly
raising \(N\) to a power.

## Reproduction and cost

~~~sh
/usr/bin/time -l nice -n 15 python3 -B trit_index.py
/usr/bin/time -l nice -n 15 python3 -B trit_rank.py
/usr/bin/time -l nice -n 15 python3 -B -c 'from trace_dyadic import price; price()'
~~~

The [coefficient checks](trit_index.py) matched 5,912
Dirichlet identities on 739 units. The 9,216 sign
and multiplicity cases had 3,060 extra passes and
12 lost allowed powers for the original trit product.
The fourth-power all-factor variant lost the 12
predicted powers. On 125 mixtures of \(3967,19,23\)
with exponents zero through four, the original,
exact and parity rules passed 16, 5 and 45. A
preliminary run included 2 as a purported odd-prime
representative, which the mixture check caught.
The corrected representatives are all above 17.
Independent truncated multiplication matched 5,376
cases each at indices eight and twelve, including
the constant. Both versions of the reduced CRT grid
verified 42 diagonal anchors, 1,092 cells and 2,658
forced first powers apiece.

On the 40-position census all five methods kept all
11 primes, including six first successes with replays.
Every method paid for generation. The factor method
also paid for its trial table and factor extraction.
The divisor method builds the divisor list by trial
through the integer square root, then computes both
the original and corrected formulas on the same list.

| Method | Remaining composites | Proof attempts | Total ms |
| --- | ---: | ---: | ---: |
| Uniform order | 29 | 17 | 0.302 |
| TF17 | 7 | 8 | 0.286 |
| TF97 | 2 | 7 | 0.293 |
| Shared divisors | 0 | 6 | 0.619 |
| Charged factorization | 0 | 6 | 0.392 |

Full-screen yield improved by \(40/11\) against
all inputs and \(13/11\) against TF97. The small
inputs use adaptive signs with TF17 exits and give
no timing extrapolation or estimate of target yield.
There is no sampling uncertainty on these finite
grids. At target the literal divisor scan visits at
least \(2^{166096403}\) positions on a prime.
Materialized indices at powers 2, 4, 8, 9 and 12
need up to 83,048,203, 166,096,405, 332,192,809,
373,716,911 and 498,289,214 bytes respectively.
They can be specified implicitly. Even with free
index preparation the coefficient has no known
affordable extractor here.

Both the exact and parity rules inherit the previous
0.093838 expected false-pass bound. For the parity
rule write \(N=w^2u\) and use the previous cofactor
sieve on squarefree \(u\) supported on allowed primes.
The [conditional price](zero_queries.md) is 56.15%
at one proposal, if selection and recovery fit
203.32 days, about 2.510 seconds per survivor after
76 days of reserves, 1 ms per raw slot and two
42.771-day proof paths including independent replay.
The full common-rate stress gives 37.63%. The
direct TF28 price recomputed to 324,870.82–325,150.04
T4-years at 50%, before operations, depending on
the density model. The short historical product
timing gives 25.721589 days per path. Doubling it
doubles the direct projection.

Apple M4, Python 3.14.6 and NumPy, one low-priority
core. The two coefficient runs, three rank runs and
direct repricing used 1.62 wall and 1.40 CPU seconds
in total, peak RSS under 39 MiB, plus development
and independent reviews. No GPU, Colab, target-sized
integers or fresh holdouts.

## Additional check fixed before repricing

Apply the same finite grid to the earlier
[half-divisor bit](eta.md) on \(N=7\bmod24\).
Check the binary cut of its Euler coefficient index
as well as the block parameter. Compare the seventh
Euler power, direct divisor parity and the odd
character of conductor three on 4,096 consecutive
indices. Require agreement on every input, including
repeats. Charge all composite passes as \(pw^2\)
with a prime cofactor. Retain the original seven
million cutoff and separately compute the first
50% crossing with the same moment model, reserves,
sieve depth and proof costs. Check the adjacent
cutoffs and the common-rate sensitivity. Changing
the cutoff requires the moment assumption for that
prefix. Credit zero gain until extraction is priced.

### A stronger scalar test on this progression

The prime-researcher review pointed back to the
ordinary divisor parity. All slots are \(7\bmod24\).
For \(\psi=\chi_{-3}\), complementary divisors have
the same sign because \(\psi(N)=1\). Each pair sums
to 2 modulo four. Thus the following bits agree:
\[
 [\sum_{d\mid N}\psi(d)=2\bmod4]=
 \tau(N)/2\bmod2=[z^{(N-7)/24}]E(z)^7\bmod2 .
\]
Here \(E(z)=\prod_{i\ge1}(1-z^i)\) and the last
equality follows from the [earlier norm proof](eta.md).
Every pass has exactly one prime with odd exponent,
and that exponent is one modulo four. Write \(N=pw^2\).
Then \(p=7\bmod24\), since a unit square is one
modulo 24. On the diagonal \(C\nmid w\), so the bit
is 1. Off the diagonal the forced factor \(r=5\bmod8\)
occurs just once, ruling out this representation.

The previous grid therefore bounds the binary bit
as well. It even works at a binary cut of the **Euler
index itself**. Write \(j_0=(N_0-7)/24\), \(d=s+22\),
\(M=J/3\) and \(j=j_0+2^d M b\).
At bit \(d+L\) the high word is
\(My+\lfloor(\lfloor j_0/2^d\rfloor+Ml)/2^L\rfloor\).
Choose all \(l\) in one interval with the same
floor. At most \(M+1\) intervals partition the low
words. A longest one has more than enough room
for every CRT class, with over 667,000 bits to spare.
The low words of \(j\) remain distinct since \(M\)
is odd. This gives rank \(2^{160}\) over the binary
field on the actual screened coefficient schedule.
This Euler-index cut uses the raw parameterization.
The separate fixed-mask bound uses digits of \(m\).

### Composite loss, price and sensitivity

When \(w>1\) it is odd and exceeds \(B\). At fixed
slot and \(w\le2^{60}\) coprime to the stride, the
prime cofactor belongs to one reduced residue class
modulo \(A\) in an interval of length \(AW/w^2\).
Brun–Titchmarsh bounds its incidence over starts by
\[
 \frac{2}{V w^2 \log(W/w^2)},\qquad
 V=\varphi(A)/A>0.14509 .
\]
For odd \(w>B\), summing \(w^{-2}\) gives at most
\(1/(2B)\) by convexity on the intervals
\([w-1,w+1]\). Beyond \(2^{60}\) count square
multiples and endpoints as before. This bounds
expected false hits in a **full raw block** by
\[
 \frac{1}{V(220000000-120)\log2}
 +\frac B{2^{60}-1}+2^{-128}<4.523\cdot10^{-8}.
\]
This part uses uniform starts and no prime-density
hypothesis. A uniform single proposal on a block
containing a prime loses at most half the expected
false count in the unconditional chance calculation.

~~~sh
/usr/bin/time -l nice -n 15 python3 -B trit_eta.py
~~~

The [independent comparisons and pricing](trit_eta.py)
matched all 4,096 coefficients, with 1,188 primes
and 209 composite passes on this small unsieved
grid. With the same 20-moment hypothesis, seven
million candidates now give a **60.84463%** lower
scenario at 2.50954 seconds per survivor. Common
rate mixtures at ±25%, ±50% and ±100% give 59.76%,
56.46% and 42.32%. On shorter prefixes the first
crossing is **5,171,260**, with 0.4999999363 just
before and 0.5000000033 at the crossing. Successive
differences increase the modeled lower bound since
the first pair of inclusion-exclusion terms dominates
the change in shortage and every later pair has
nonnegative difference. The code checks these
inequalities with rational arithmetic. Selection
would have 3.3970 seconds per survivor, or 1.9678
and 0.5386 at twice and three times the product cost.
Even the ±25% mixture gives only 49.25% at that
shorter prefix. The cutoff is a model calculation
with no margin for a material rate error. Two runs
added 0.46 wall and 0.39 CPU seconds, below 36 MiB
peak RSS. The direct time estimate is unaffected.
