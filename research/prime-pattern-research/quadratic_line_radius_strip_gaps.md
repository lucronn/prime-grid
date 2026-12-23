# Removing realized strikes from a geometric strip word

## Frozen test · 2026-12-18

Use the three [whole strip words](quadratic_line_radius_strip_direct.md)
with an extra sieve over split primes in \((2^{20},2^{24}]\).
Keep the signed wrap and compare against precisely the same
positions, powers of the fixed tag, and original prime flags.
Count actual changes to composite markers. Charge the original
full exterior and composite debit on all planned positions.

* Try to generate all strikes by short modular rotations, at
  most 23 levels per prime root, using 80 fractional bits for
  the wrap and exact corrections. Compare every rotation at
  moduli 1 through 11, all starts, strides and positive window
  widths, and lengths 1, 2, 5 and 12 against direct reduction.
* At \((k,Q)=(4,31),(5,61),(6,97),(6,119),(7,191)\)
  take \(L=1\), split primes 7, 17, 23, 31, 41 and 47,
  starts \(0,1,Q-1,\lfloor Q/2\rfloor,\lfloor Q/2\rfloor+1\),
  steps \(0,1,2,3,7,17,23,31,Q-1,\lfloor Q/2\rfloor\)
  reduced modulo \(Q\), length 16 and precisions 4 and 80.
  Check every root stream against signed integer divisibility,
  including zero stride, singular periods and wrap repair.
  Use positive-point parity for the final word. Require a
  counterexample to skipping wrap repair and test whether
  deleting composite strikes ever changes the actual word.
  Verify all common-step differences and run sums.
* For a random production draw predict that, with joint
  probability above .999, at least .815 of each array
  survives, no 256-term arithmetic progression survives
  intact, and every common-step decomposition needs at
  least .09 times the array length in pieces. Use the
  768th moment of the number of surviving pairs at a lag,
  with threshold .725 times the array length. Charge all
  lags, all three arrays and all CRT boundary cells.
  Check the scalar cost including setup, testing, proof
  and replay. No new prime labels, model fitting or cloud.

## The exact word being computed

Use the [signed geometry](quadratic_line_radius_strip.md)
with \(X=2^{166096417},\ A=X-1,\ L\) the split wheel
through \(B=2^{20}\), \(Y=A/(L\sqrt X)\), and the same
odd \(Q>Y>2^{82292758}\). Each array independently draws
uniform \(a,b\bmod Q\), with length \(n=2^{20},2^{21}\)
or \(2^{22}\). Write
\[
 U=(a+(Q+1)/2)\bmod Q,\qquad
 u_i=(U+ib)\bmod Q,\qquad y_i=2u_i-Q,\qquad
 N_y=A^2-XL^2y^2 .
\]
This is the signed representative in \([-Q,Q)\). Keep
the [theta marker](quadratic_line_radius_strip_mask.md)
\(c(a+ib)=[q^{N_{y_i}}]\Delta^9\) on \(|y_i|<Y\), zero
elsewhere. The equivalent exponent 17 also works.

Let \(\mathcal P\) contain every prime \(p=1,7\bmod8\)
in \((B,2^{24}]\), \(P=\prod_{p\in\mathcal P}p\), and
\(s_i=[(N_{y_i},P)=1]\) even outside the positive range.
Every \(p\) has exactly two simple roots in \(u\) since
\(p\nmid AL\) by the [divisor census](quadratic_line_proth_density.md)
and two is a square there. Other odd primes through this
limit cannot strike. For the fixed order-\((2^{32}+1)\)
tag \(\alpha\), the new response is
\[
 V_s=\sum_{i<n}s_i\alpha^i c(a+ib)
   =[z^a]C(z)F_s(\alpha z^{-b}),\qquad
 F_s(t)=\sum_{i<n}s_i t^i,\quad z^Q=1 .
\]

Every positive label exceeds \(5X\). All deleted marks
therefore belong to composites. A strike with valuation
one at \(7\bmod8\) even forces the original marker to
vanish by the two norm forms. General strikes can change
the response. Couple both responses to the same core
prime flags. Only a composite mark or an exterior prime
can cause a discrepancy in the filtered response relative
to those flags. Count these on **all** original positions,
including duplicates. Thus the [direct word calculation](quadratic_line_radius_strip_direct.md)
still charges
\[
  7340032\, (.0004/2^{23}+2^{-45})+2^{-100}
\]
including sampling failure. There is no additional loss
for using an exact sieve. All original random positions
are retained for the probability argument. No survivor
independence conditional on the revealed mask is needed.

## Output-sensitive generation of a wrapped sieve

For \(p\nmid Q\) and each forbidden \(u\)-residue \(r\), put
\[
 c_p=(U-r)Q^{-1}\bmod p,\qquad d_p=bQ^{-1}\bmod p .
\]
The strike condition is
\(\lfloor(U+ib)/Q\rfloor=c_p+i d_p\bmod p\).
Use \(D=2^{80},\ v=\lfloor DU/Q\rfloor,\ w=\lfloor Db/Q\rfloor\).
The floor of \((v+iw)/D\) is exact except possibly at
\((v+iw)\bmod D\ge D-n\), because truncation loses less
than \((i+1)/D\). Enumerate that guard set once as
\((v+n+iw)\bmod D<n\). Away from it, the exact strike
test becomes
\[
        (v-Dc_p+i(w-Dd_p))\bmod(pD)<D .
\]
On the guard set recover the exact \(u_i\) by wide
arithmetic and repair every affected root stream. For
fixed \(b\), each value of \(v\) has probability at most
\(1/D+1/Q\). Thus across the three arrays the expected
number of guard sites is at most
\(\sum_n n^2(1/D+1/Q)<1.91\cdot10^{-11}\).
The fallback makes the answer exact even at such sites.
If \(p\mid Q\), solve \(U+ib=r\bmod p\) directly. At
\(p\mid b\) use all indices or none according to \(U\).

### Enumerating a modular interval

Find all \(0\le i<n\) with \((x+ih)\bmod M<W\) for
\(0<W\le M\), reducing \(x,h\) modulo \(M\). Handle
\(h=0\) directly. If \(h>M/2\) reverse the index order
and recover original indices on return. Now let
\[
            J=\lfloor(x+(n-1)h)/M\rfloor\le\lfloor n/2\rfloor .
\]
If \(h\le W\), intersect each interval
\(jM\le x+ih<jM+W\), \(0\le j\le J\), with the index
range using two integer ceilings. Every complete entry
into a new revolution yields at least one output.
If \(h>W\), the first revolution contributes only
\(i=0\) when \(x<W\). In revolution \(1\le j\le J\)
the only possible index is \(\lceil(jM-x)/h\rceil\).
Its remainder is \((x-jM)\bmod h\). Find the successful
revolutions recursively with length \(J\), modulus \(h\),
start \(x-M\), stride \(-M\) and width \(W\).

There are at most 23 nonempty recursive levels, with
\(nM\le2^{126}\) in the rotation arithmetic. A stream
with \(K\) hits needs at most \(23(1+K)\) visits counting
a recursion node and each returned index at each level.
This counts visits, each with several short integer
operations. The setup separately requires the original
wheel and period, six large uniform draws, six fixed-point
quotients, and residues of \(U,b,Q,L\) at the sieve primes.
A shared product and remainder tree suffices for the
residues. Compute \(X\bmod p\) from the exponent, solve
the two roots modulo each \(p\) once, and process streams
one at a time. OR the struck positions in a bitset of
917,504 bytes for all three arrays. Include root generation,
wide setup, guard repair, bitset work and final extraction
in any timing comparison.

The split census gives 497,762 primes. Summing \(2/p\)
with directed integer truncations at 56 fractional bits gives
\[
       .18215390309<\lambda=\sum_{p\in\mathcal P}2/p
                <.18215390310,\qquad P<2^{11946288}.
\]
Each position is uniform, so the expected number of
strikes counting multiplicity is at most
\(\sum_n n(\lambda+2|\mathcal P|/Q)<1337015.478\).
Allow every guard site to create an extra hit at every
root, as well as the three guard streams. This bounds
the expected node and returned-index visits by **99,442,582**
compared with 3,653,589,008,384 prime-position pairs in
a dense scan. The bound measures the sieve stage alone.

## A simultaneous bound for the realized gaps

Put \(\sigma=\prod_{p\in\mathcal P}(1-2/p)\). Using
\(-t/(1-t)\le\log(1-t)\le-t\) gives
\[
 .8334727668<\exp(-\lambda/(1-2/B))\le\sigma
    \le\exp(-\lambda)<.8334730565 .
\]
The true signed survival probability differs by at
most \(P/Q\) by complete periods. The slots are pairwise
independent, including at zero or nonunit stride in
the unconditioned draw. Hence for \(S=\sum_i s_i\)
\[
 \Pr(S<.815n)\le \frac{.14}{n(.833-.815)^2}.
\]
Summed over all lengths this costs less than .000721143.

For higher joint probabilities partition the \((U,b)\)
square into \(P\)-by-\(P\) integer squares. Discard clipped
edges and any square where some \(\lfloor(U+ib)/Q\rfloor\)
changes. On a discarded crossing square every point
has \(U+ib\) within \((i+1)P\) of a multiple of \(Q\).
For fixed \(b\) its residue is uniform. Thus total discarded
mass is at most \(\sum_n(2+n(n+1))P/Q<2^{-100}\).
On every remaining square, all wraps are fixed and the
two residues modulo every sieve prime are jointly uniform,
independently across primes by CRT.

For any \(h\) distinct slot indices the forbidden sets at
\(p\) are two parallel lines per index. Two indices have
joint strike probability \(4/p^2\) unless their difference
is divisible by \(p\), when the probability is at most
\(2/p\). Each nonzero difference below \(2^{22}\) has
at most one such divisor above \(B\). Inclusion-exclusion
through pairs, \(1+t\le e^t\), and
\(\sum_p4/p^2\le 2\lambda/B\) give on each full square
\[
 \Pr(\text{all }h\text{ survive})
 \le \exp\!\left[-h\lambda+\binom h2(2+2\lambda)/B\right]
 \le \rho^h\exp(1.2h(h-1)/B),\qquad \rho=.834 .
\]
This estimate includes shared prime strikes and the
realized integer wraps. There are at most \(n^2/255\)
arithmetic progressions of length 256 with positive
step inside an array. Summing this bound at \(h=256\)
over all of them and all lengths costs less than
\(6.425\cdot10^{-10}\).

### All common differences at once

For \(1\le d<n\) put \(Z_d=\sum_{i<n-d}s_i s_{i+d}\).
Expand \(Z_d^m\) into ordered lists of \(m=768\) edges
with repetition. For a list having \(h\) distinct endpoints,
use the preceding joint bound with its exponential term
increased to that at \(2m\). To sum the remaining weights
\(\rho^h\), append one edge at a time. After \(j\) edges
at most \(4j\) choices intersect a previous endpoint,
since each endpoint belongs to at most two lag-\(d\)
edges. Charge multiplier one there and \(\rho^2\)
elsewhere. The sum of multipliers per extension is at
most \(n\rho^2+4j(1-\rho^2)\). Markov's inequality
and the product of these bounds give
\[
 \Pr(Z_d\ge .725n)\le
 \left(\frac{\rho^2}{.725}\right)^m
 \exp\!\left(\frac{1.2(2m)(2m-1)}B+
 \frac{2m(m-1)(1-\rho^2)}{n\rho^2}\right).
\]
Summing over every lag and all three lengths costs
less than .000002015. Including the discarded CRT
squares, the survival bound and the progression bound,
all conclusions hold jointly with probability above
**.999**. These inequalities concern the workload.
There is no proposal to abandon the exceptional draws.

## Counting through to the scalar

For a chosen positive step \(d\), the survivor runs are
the maximal progressions \(i,i+d,\ldots,i+(\ell-1)d\)
contained in the mask. Their number is \(S-Z_d\), with
\(Z_d=0\) for \(d\ge n\). They give the exact form
\[
 F_s(t)=\sum_{\rm runs} t^i G_\ell(t^d),\qquad
 (1+t^d)F_s(t)=\sum_{\rm runs}(t^i+t^{i+d\ell}) .
\]
All endpoints in the last polynomial are distinct.
Any expression as a sum of scalar multiples of such
geometric pieces of **one common step**, even with
overlaps and cancellation, needs at least \(S-Z_d\)
pieces, since each contributes at most two endpoints.
This proves minimality for the formal mask. For
\(1\le d<n\) and \(b\ne0\), distinct exponents below
\(n+d\) also stay distinct in the cyclic substitution
if the orbit length exceeds \(2n\), which fails with
probability below \(2^{-758}\) per array by the
[orbit count](quadratic_line_radius_strip_mask.md).

The joint event above therefore requires at least
5,982,127 survivor taps, **660,604 common-step pieces**
or **1,321,208 endpoints** over the three words, even
choosing the best step separately after seeing each
mask. Allowing mixed steps with every piece itself
strike-free still requires **23,461 pieces**, since
each has length at most 255. Arbitrary mixed-step
cancellation lies outside that last bound.

To evaluate one run sum by cyclic prefixes, use
\(R_d=(1+\alpha^d S_{bd})^{-1}c\) where \(S_{bd}\)
translates by \(bd\). For \(1\le d<n\) its denominator
is invertible because the order of \(\alpha^d\) exceeds
one and is coprime to \(Q\). Each endpoint \(j\) needs
\(\alpha^j R_d(a+jb)\). A finite backward pass over
the runs themselves visits every surviving position.
Using a dense cyclic prefix instead still scans an
orbit longer than \(2^{41146000}\) except with the
same exceptional probability, since \(d\) is a unit.

An alternative is to leave the original geometric mask
intact and replace the tape by
\(c'(j)=c(j)[(N_{y(j)},P)=1]\). The [global scalar rank proof](quadratic_line_radius_strip_rank.md)
applies verbatim whenever \(c'\ne0\). Reflection survives,
the diagonal uses any surviving mark, and the valuation
witness primes above \(2^{24}\) still force every required
off-diagonal zero. Consequently the exact cyclic recurrence
order exceeds \(2^{2835976}\) and the exact start-by-stride
separation rank exceeds \(2^{2835954}\). A dense separated
sum at one bit per term and 320 decimal GB/s takes over
\(2^{2835887}\) years. These counts leave open direct
arithmetic on the actual scalar at a drawn pair \((a,b)\).

### Cost and controls

Use the [one-year projection](quadratic_line_radius_strip_direct.md)
with 75 days covering setup, sampling, sieve, decoding,
validation and retries, 1 ms per original position and
two deterministic quarter-power paths for proof and
independent replay. Allow the projected doubling to cost
zero, 1 ms or one square. The table gives the remaining
average seconds per unit on the joint event for all
three queries. Each column uses the entire remaining
budget, so it also covers shared coefficient work.

| Doubling | Survivor tap | Common-step piece | Mixed strike-free piece |
| --- | ---: | ---: | ---: |
| Free | 3.44426 | 31.18960 | 878.22222 |
| 1 ms | 3.38872 | 30.68673 | 864.06285 |
| One square | 3.07276 | 27.82549 | 783.49717 |

For comparison, testing even the lower tap count
individually by the projected full proof path would
consume 421,560 to 632,341 T4-years for an exhaustive
pass before independent replay. No measured T4 timing,
learned ranking or prime-density estimate enters this
calculation. The next test needs a joint arithmetic
evaluation of the remaining coefficients, with its
setup and extraction included.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_gaps.py
~~~

The [standalone replay](quadratic_line_radius_strip_gaps.py)
passed all 17,424 rotation controls, 5,490 signed root
streams including 580 singular-period cases, and
3,920 final word comparisons over all lags. The
deliberately coarse quantization needed 692 root-site
repairs. Removing 30 composite marks changed 30 of
245 test words. The two M4 runs together took .96
CPU seconds, 1.73 wall seconds and at most 25,935,872
bytes RSS per process. The second run included the
three guard streams and their possible extra hits
in the projected visit count.
