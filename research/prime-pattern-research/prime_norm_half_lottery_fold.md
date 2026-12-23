# A finite binary mask for the two translated slabs

## Protocol · 2026-12-20

Use the [width-two lottery](prime_norm_half_lottery_slope.md).
Keep the same 7,900,000 core labels. Test both their original
register order and a permutation numbering the two slabs
consecutively. Predict that a single binary polynomial in the
row shift, with a second copy of its recurrence displaced by
the dyadic stride, gives all 64 bits at consecutive row shifts.
Allow 252 ordinary endpoint corrections, then try omitting
them with a .50 net lower bound. Require a bound on the number
of distinct Euler inputs both before and after cancellations.
Charge numerator preparation, all downstream queries and
proof and replay. No extrapolation from small prime rates.

* At \(R=3950000,\ M=R-63\) use the physical polynomial and
  [window seed](prime_norm_half_lottery_window.py). Construct
  the reciprocal modulo \(x^M\) by Frobenius, check by direct
  multiplication and check both terminal numerators against
  register jumps. Count the taps in the rational numerator,
  distinct downstream coefficient indices, finite support
  within and across slabs, and support after all 64 shifts.
  Test whether any of the 31 nonzero states with a blank
  projection can also give a blank after \(R\) steps. Price
  the prehistory of a direct, untruncated reciprocal. Use
  packed bits in the **row index** only.
* Use \(R=8,11\), six output bits, Euler origins
  \(5+20(a+i(2b+1))\), \(0\le a,b<3\), and a dyadic
  stride 2048. On the physical register compare the
  projected coefficients with the positive norm counts
  and the original and permuted slot orders separately.
  Compare a direct finite mask, its two-end rational
  version and ordinary input tape expansion. Check all
  dyadic target residues. Require counterexamples to
  dropping the endpoint correction, keeping only the
  initial numerator, and reversing the slab weights.
  Reject an identity on any mismatch. Use one low-priority
  thread and no production candidate arithmetic.

### Follow-up after the one-mask replay

Keep the exact original order and split the 64 shifts by
parity. Predict that two scalar masks at 32 common targets
give the unpermuted output with 124 distinct possible edge
labels. Test the two endpoint numerators of all four slab
tapes in the physical ring against multiplication by the
same denominator. Count shared scalar indices, live mask
terms and edge debit. On the same small rows test all six
original bits using the parity split, with the full mask
and all endpoint terms. Check the Frobenius generalization
at \(b=2,4,8,16,32,64\) on the physical ring with the
first and last slot and a mixed support, including reversal
of the register power after lifting.

### Exact endpoints at the original dyadic targets

Before the follow-up run also test one feedback term at
\(2g-s\), where \(g\) is the dyadic stride and \(s\)
the row shift. Use the full even and odd masks and two
ordinary seed filters at the boundaries. Predict exact
agreement with the entire original scalar window including
every guard. Test all 64 bits on each of the 18 small panels.
The feedback recurrence can query positions up to 32 rows
past the upper edge. For these controls increase \(g\) to
8192 so that all auxiliary starts remain below \(g\).
Use direct positive counts as reference, a literal finite
feedback sum, and both missing-boundary controls. Count
distinct full-size auxiliary positions and time the
full-size packed even/odd mask construction separately.

## Result

The original width-two numerator folds into **two finite
binary masks, two register endpoints and one feedback tap**
at \(2g-s\). The masks have a common 23-term denominator
in the row variable and four short numerator polynomials.
All 64 original targets still have the same dyadic residue.
Expanding the feedback alone takes 1,088 coefficients of
one masked Euler product and 2,048 ordinary Euler positions.
The [protected floor](prime_norm_half_lottery_slope.md)
above .50019812 applies with no extra endpoint loss.

Alternatively the unguarded, original register needs **two
finite scalar products on 32 common targets** with an extra
124 original edge labels for an exact answer. Omitting
those labels leaves a conditional lower bound .50018238.
A permutation gives one finite scalar product at 64 targets
with a .50016522 floor. These counts price the descriptions.
The packed masks took about .02 CPU seconds to construct,
but a literal evaluation still visits millions of live
terms per scalar. Neither the weighted Euler coefficients
nor the separate ordinary coefficients are priced oracles.

## Exact feedback before sectioning

Use the [translated starts](prime_norm_half_lottery_slope.md)
with \(R=3950000,\ n=2R,\ X=2^{332192840}\),
\(g=X/2^{14},\ s=m(2b+1)/24\), \(e_i=e_0+i s\)
and \(\eta=e_{R-1}\). Let
\[
    x=z^s,\qquad y=z^g,\qquad w=y^2/x=z^{2g-s}.
\]
We have \(s<X/(24\cdot 2^{87})\) and
\(e_0>X/(24\cdot 2^{27})\), so \(e_0/s>2^{60}\)
and \(g/s>3\cdot2^{76}\). The same start interval
estimate as in the sampler gives \(\eta+32s<g\)
since \(R+32<2^{22}\).

Use the [binary register](prime_norm_half_lottery_window.md),
its seed \(r\), and \(a_t=\ell(rT^t)\). In the
row-reversed index \(h=R-1-i\), define
\[
 S_h(y)=\sum_{t\ge0}a_{2h+t}y^t
       =\frac{B_{rT^{2h}}(y)}{D^*(y)},\qquad
 M(x,y)=\sum_{h<R}x^h S_h(y).
\]
The exact original request is
\([z^{\eta+kg}] E(z)^7 M(x,y)\), \(1\le k\le64\).
Taking two register steps gives
\(S_h=a_{2h}+y a_{2h+1}+y^2 S_{h+1}\).
Multiply by \(x^h\), sum and retain both ends. Then
\[
 \boxed{\displaystyle
 M(x,y)=\frac{A(x)+y B(x)+w\big(S_0(y)+x^R S_R(y)\big)}
                    {1+w}},\qquad
 A(x)=\sum_{h<R}a_{2h}x^h,\quad
 B(x)=\sum_{h<R}a_{2h+1}x^h .
\]
Only nonnegative ordinary \(z\) powers occur. This
identity holds on all tapes, including marked guards.
The two endpoint contributions restore the finite
row interval even when the auxiliary intervals overlap.

For \(q=0,1\), write \(P_q(x)\) for the first 69
coefficients of \(D^*(x)\sum_{h\ge0}a_{2h+q}x^h\).
Since \(T^2\) is Frobenius conjugate to \(T\), this
product is already a polynomial of degree below 69.
The initial and terminal polynomials give
\[
         A=\frac{P_0+x^R P_{2R}}{D^*(x)},\qquad
         B=\frac{P_1+x^R P_{2R+1}}{D^*(x)} .
\]
In total the factored description uses six binary
polynomials of degree below 69, the fixed \(D^*\)
in two variables, and \(1+w\). The feedback is
short in number of taps. Its gap has two-adic order
\(d-2\), so it cannot simply be divided by \(g\)
through the entire section. The next expansion accounts
for its carries and terminal cutoff explicitly.

### Exactly which coefficients are needed

Write \(F=E^7\) and \(K=F(A+yB)\). For target \(k\)
sum
\[
 [z^{\eta+(k-2p)g+ps}]K,\qquad
               0\le p\le\lfloor k/2\rfloor .
\]
Negative levels cannot enter by \(\eta+33s<g\)
and \(2g-s>0\). These are 1,088 distinct positions
since the level and \(p\) recover \(k\). For each
\(1\le p\le\lfloor k/2\rfloor\), add
\[
 \sum_{j=0}^{k-2p}
 \left(a_{k-2p-j}F_{e_{R-1+p}+jg}
      +a_{2R+k-2p-j}F_{e_{p-1}+jg}\right).
\]
The two sets of edge rows are \(R,\ldots,R+31\)
and \(0,\ldots,31\). Their union over all \(k\)
uses \(2\sum_{p=1}^{32}(65-2p)=2048\) distinct
ordinary positions. They include auxiliary positions
outside the sampler. The feedback identity cancels
their contributions exactly, so no additional prime
probability or new proof proposal is used. Expanding
all edge sums separately takes 44,704 terms including
zero weights. This expansion is an alternative to
maintaining the feedback as a formal series.

The test seed gave \(1{,}976{,}125\) and \(1{,}973{,}072\)
live terms in \(A,B\). Their four short numerator
weights were 45, 38, 43, 33. At 32 of the 1,088
positions only \(A\) is in range. Thus direct expansion
uses 4,233,588,032 live mask terms before the edge sums.
Sharing the unweighted input costs at most
\(65(R+32)=256752080\) distinct positions. Expanding
and canceling first recovers the original rectangle.

## Two unguarded alternatives

### Original order

Set \(l=2t+q,\ 0\le t<32,\ q=0,1\), \(M_2=R-31\),
\[
  A_j^*(x)=\sum_{h<M_2} a_{2(h+31)+j} x^h,\qquad
  K_q=F(A_q^*(x)+y A_{q+1}^*(x)).
\]
Take \(K_q\) at \(\eta+g-(31-t)s\). In each slab
the input row is \(i=R-1-(31-t)-h\), so the
observed interval is \(t\le i<t+M_2\). The exponent
in the register for slab \(j\in\{0,1\}\) is
\(2(R-1-i)+1-j+l\), precisely the original one.
For exact answers add the omitted terms using those
same weights. Across all 64 outputs the missing
positions are contained in the first and last 31
rows of both slabs.

The 32 targets in this pair of products differ by
\(s\). They share all sections through depth \(d-2\).
After \(j\) more binary steps they require exactly
\(\min(32,2^j)\) target residues since \(s/2^{d-2}\)
is odd. The three masks share one denominator as
above. Querying instead \(F/D^*(x)\) uses at most
\(4(69+31)=400\) distinct indices, with 398 for
the test seed. The large prefix price below applies.

More generally take \(b=2,4,8,16,32,64\), raise
the unseeded original register to power \(b/2\)
and project after the same random unit multiplication.
Each address is multiplied by \(b/2\bmod(2^{23}-1)\),
a permutation on the full orbit. Invert that Frobenius
power **after** lifting and unscaling before the original
decoder. The differences remain units or nonunits as
before. For \(l=bt+q,\ 0\le q<b\), replace 31 by
\(c=64/b-1\) and use weights
\(a_{b(h+c)+(1-j)b/2+q}\) on slab \(j\).
This gives \(b\) masks on \(64/b\) targets each,
with at most \(4c\) distinct missing labels and
\(4(69+c)\) distinct rational indices. The tap
count and cost of constructing all \(b\) outputs
must still be charged.

### One mask by numbering the slabs consecutively

Use the permutation \(i+Rj\) of the \(n\) labels.
This changes the order fed to the decoder. It preserves
the number of pairs of both types and the uniform
projection bound on arbitrary fixed supports.
Set \(M_1=R-63\) and form
\[
 A_j(x)=\sum_{h<M_1} a_{h+63+jR}x^h,\qquad
 0\le j\le1.
\]
Use the 64 coefficients of \(F(A_0+y A_1)\)
at \(\eta+g-(63-l)s\). The observed rows
\(l\le i<l+M_1\) have weight
\(a_{R-1-i+R(1-j)+l}\) in slab \(j\).
The finite feedback has disappeared. The number of
target residues becomes \(\min(64,2^j)\) at depth
\(d-2+j\). The first and last 63 rows per slab
supply at most 252 distinct ordinary inputs for
exact correction.

For either unguarded version take the
[projected floor](prime_norm_half_lottery_window.md)
with zero guard debit, less the original within-row
pair correction \(n\gamma(\eta_{\rm sieve}-C/L^2)\).
This gives .50019900536 rounded down. Ignoring the
edge labels only costs their union of prime events,
since the ordinary false-mark budget already covers
the whole rectangle. With \(V=.2811039304,\ L=2^{21}\)
the additional debit is at most \(124V/L\) or
\(252V/L\), respectively. The [sampling assumptions](prime_norm_half_lottery_slope.md),
including Dirichlet GRH, zero prior exclusions and a
correct reader within budget, apply throughout.

## Cost of obtaining the masked coefficients

### Finite masks and the unbounded reciprocal

For any of these lengths \(M\) use
\[
 J_M(x)=\prod_{h=0}^{21} D^*(x^{2^h})\bmod x^M
           =1/D^*(x)\bmod x^M.
\]
Multiplying by \(D^*(x)\) leaves \(D^*(x^{2^{22}})\),
equal to one at that precision. Multiply by the
appropriate initial numerator and truncate **before**
substituting \(z^s\). This uses 381 nonconstant packed
shift-xors for the inverse at each tested length,
then one shifted copy per live numerator term. The
two length-\(R\) masks occupy 987,500 packed bytes.
The shared denominator and terminal equality were
checked by multiplication. These operations remain
small because the bit index is the row number.

In the one-mask version, multiplying each tape by
\(D^*(x)\) gives the two initial and two terminal
numerators, with weights 29, 34, 38, 29 for the
test seed. For a given slab and endpoint the 64
offsets and 69 possible taps give at most 132
distinct sums. The four sets gave 132, 126, 131,
130, or **519** coefficients of \(F/D^*(x)\)
out of a possible 528.

This can hide a prohibitive prehistory. For example,
an upper-slab initial query has row depth greater
than \(3\cdot2^{76}\). The coefficients of \(1/D^*\)
are a nonzero register sequence of period dividing
\(P=2^{23}-1\). The [character bound](prime_norm_half_lottery_window.md)
gives at least \((2^{23}-8192)/2\) ones in each
complete period of length \(P\). Thus explicit
expansion of even that query has at least
\[
 \left\lfloor3\cdot2^{76}/P\right\rfloor(2^{23}-8192)/2
     =113226128622035579437056
\]
live weights. At one bit each and 320 decimal GB/s
this takes over 1,402 years. This is a price for
that expansion alone. The finite reciprocal cancels
the long prehistory algebraically.

### How much remains after cancellation

For any unit seed the one-mask scalar still uses at
least \(3701601-126=3701475\) and at most 4,198,400
live inputs by the full-orbit character bound. The
two slabs are disjoint. At the full dyadic cut
\(g=2^v\), each live row contributes a distinct
residue since \(v_2(s)=d-2\) and \(R<2^{22}\).
Two contributions in the same row multiply the same
Euler section at different high degrees. They do
not cancel as polynomials. The [section independence](prime_norm_half_lottery_sections.md)
applies to these infinite continuations. It leaves
combinations on a fixed short prefix open.

An interior label can miss all 64 outputs only if
the corresponding register state has its first 64
observations zero. There are only 31 such nonzero
states and the orbit of a unit seed has no repeats
on the core. Further, for each of these 31 states
the replay checks that multiplication by \(T^R\)
leaves the blank subspace. Thus every interior row
has a live input in at least one slab. The union of
inputs covers at least \(n-252-31\) labels and
\(R-126\) rows. The fixed seed yielded 1,974,173
and 1,974,965 live terms in the two masks, 2,962,430
distinct rows per scalar, 7,899,998 labels and all
3,950,000 rows in the union. These are dependencies
on freely supplied input bits. They place no general
lower bound on a reader using both quadratic supports.

### Calendar

Use the [original calendar](prime_norm_half_lottery_slope.md)
including 16–80 seconds for 41,524,218 input bytes,
10,800 setup seconds, 75 days reserve and the two
independent proof passes. Each pass uses 546,863,877
squares at .0066899224 seconds and 761,534,917 linear
actions at zero to .001 seconds. For the estimates
allow .001 seconds for each of \(n+69\) streamed
register actions, and .001 seconds per counted
coefficient visit. Full-size address arithmetic,
slot generation, acquisition, decoding, retries and
traffic must fit in the remaining seconds.

| Expansion | Visits | Remaining seconds |
|---|---:|---:|
| Exact feedback, shared input upper | 256,752,080 | 15,940,444–17,463,578 |
| Exact feedback, repeated test-seed terms | 4,233,632,736 | 11,963,563–13,486,697 |
| One mask, shared core upper | 7,900,000 | 16,189,296–17,712,430 |
| One mask, repeated test-seed terms | 252,744,832 | 15,944,451–17,467,585 |
| One mask, repeated uniform upper | 268,697,600 | 15,928,498–17,451,632 |

The repeated one-mask counts use the edge debit.
The shared core includes the input for exact correction.
There is no training or change in measured prime yield.
No affordable method to evaluate the masked product
has been demonstrated. The [direct discovery projection](prime_near_precision.md)
therefore remains 139,017–159,354 years for 50% on
one M4 thread and one T4. A next test could operate
on the exact finite reciprocal while producing only
the requested scalar section, retaining the cancellation
between the two edges through the odd part of \(s\).

## Replay

Run [the control](prime_norm_half_lottery_fold.py)
with the [single-thread command](prime_norm_half_mix.md)
and this filename. The 108 permuted and 108 original
parity-split bits agreed, including every omitted
term. In the permuted control, dropping the edges
changed 56 bits, using the infinite initial numerator
changed 49 and reversing the slabs changed 45. All
216 depth checks matched. All 1,152 original feedback
coefficients agreed with positive norm counts. Dropping
the upper edge, lower edge or both changed 565, 583
and 510 results respectively. These are independent
arithmetic controls on small instances. A separate
implementation at target scale remains open.

The initial M4 run used .46 user and .06 system
seconds, .70 wall and 59,064,320 bytes maximum RSS.
The first follow-up was interrupted during a quadratic
packed-tape unpack in the old toy helper, after
29.43 user and .08 system seconds, 29.67 wall and
67,321,856 bytes maximum RSS. Using direct enumeration
of the two small quadratic supports brought the full
replay to .65 user and .05 system seconds, .73 wall
and 64,585,728 bytes maximum RSS. This includes
.019373 CPU seconds preparing and checking the two
permuted masks, .021419 for the original even/odd
masks and .026815 for the parity split. Total timed
M4 CPU 30.73 seconds. No GPU, cloud or production
prime testing.
