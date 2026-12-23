# Low dyadic moments on the actual rounded cube

## Protocol and two controls · 2026-12-19

Use the [23-shift wheel](prime_cube_certificate.md), the
fixed unit targets of the [ordinary mark construction](prime_cache_compat.md)
and the two adaptive groups in the [count decoder](prime_cache_sums.md).
Seek a single small integer-ring reply to each request. Use
an ordinary unweighted tag mask. Require exact decoding on
every record multiset below a cap, including even records
at one label and cancellation in the adaptive half. Check
the prime law on the modified shifts, including the costs
of selection, finite precision and rejection. A positive
test must avoid enumerating the labels for decoding. The
price for acquiring a norm coefficient remains separate.

Put \(H=332192808,\ k=H/2,\ X=2^H,\ d=164585019\),
\(S=2^{d+1}\), \(m=SW\) for the odd primorial through
\(2^{20}\), \(K=2^{k+450}\), \(C=2048\) and
\(Y=\lfloor X/(256m)\rfloor\). Keep \(A=A_0+ma\) with
the original uniform \(0\le a<K\). Ordinary labels are
\(N_e=A+m\sum_j e_j\Delta_j\). On a requested subset
let \(R\) count positive odd pairs including multiplicity.
Let \(C_j\) count those records with bit \(j\) set. Thus
the required reply consists of \(R\bmod2\) and all
\(C_j\bmod2\). Every calculation below concerning the
counts holds for **arbitrary** integer multiplicities.
For the probabilistic use take total records below \(2^b\)
on the whole grid. One [Markov charge](prime_cache_edges.md)
of \(2^{23-b}\) suffices for both calls because the
second is a subset of the first.

### A control changing only the low bits of the length

First keep the original primes \(r_j\in(2^{102},2^{103})\),
numerators \(b_j\) and \(P=\prod r_j\). Take
\(t=2369+b+5,\ Q=2^{t+1}\). Round \(Y\) down to a
multiple \(Y'\) of \(Q/C\), so \(Y'\ge K/2\) since
\(K/2\) is itself such a multiple. With
\[
 \Delta_j=\lfloor CY'b_j/r_j\rfloor,\quad
 s_j=CY'b_j\bmod r_j,\qquad
 M=\sum_e (\text{records at }e)\,(N_e-A)/m,
\]
we have
\[
 -PM\equiv B=\sum_j(P/r_j)s_j C_j\pmod Q,\qquad
                  0\le B<23P2^b<2^t.                         \tag{1}
\]
Except if \(r_j\mid Y'\), each term other than \(j\)
vanishes after reduction modulo \(r_j\), and the
coefficient of \(C_j\) is a unit. Each \(C_j<r_j\).
The [original Fourier proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
works with this fixed length. Abort if any prime divides
\(Y'\). The union bound costs at most \(23\cdot2^{21}/2^{94}
<2^{-68}\). For \(b=32\) this uses 2,406 moment bits
and one parity bit. An unchanged arbitrary length would
leave the term \(CY'\sum_j (P/r_j)b_j C_j\) in (1).

## A second sampler using two independent scales

For \(b=27,28,32,40\), now put
\[
 t=23(b+1)+b+5,\quad Q=2^{t+1},\quad J=\lfloor Y/Q\rfloor.
\]
Use independent draws for the high and low parts
\(\Delta_j=Q U_j+L_j\).

* For \(U_j\) use the original rounded law with length
  \(J\), high primes \(r'_j\in(2^{102},2^{103})\) equal
  to five modulo six, and high numerators \(b'_j\).
  The two prime pools are disjoint.
* For \(L_j\), choose a prime \(r_j\in(2^b,2^{b+1})\)
  from all primes there and \(v_j\) uniformly from
  \(1,\ldots,r_j-1\). Stochastically round \(Qv_j/r_j\)
  to an integer. If its remainder on division is
  \(\rho_j\), round up with probability \(\rho_j/r_j\)
  and otherwise round down. Use independent coins.
  Thus \(0<L_j<Q\), and
  \(s_j=Qv_j-r_jL_j\) equals \(\rho_j\) or \(\rho_j-r_j\),
  always nonzero with \(|s_j|<r_j\).

Require distinct primes within each pool, by charging
the collision event after the independent-draw analysis.
We have \(K/2\le QJ\le Y\). In particular the physical
label interval and proof parameters are preserved, with
no wrap in the label sum and no change to \(d\).

For \(P=\prod r_j<2^{23(b+1)}\), equation (1) holds
with these new signed \(s_j\) and the bound replaced by
\[
 B_{\min}=(2^b-1)\sum_{s_j<0}(P/r_j)s_j,\qquad
 B_{\max}=(2^b-1)\sum_{s_j>0}(P/r_j)s_j,\qquad
 B_{\max}-B_{\min}<2^t.
\]
Recover \(B\) from just its lowest \(t\) bits by adding
the least nonnegative residue of \(B-B_{\min}\) to
\(B_{\min}\). The individual counts follow as above.
This also proves that every subset sum is distinct
already modulo \(2^t\), by considering one record.
Draws with repeated primes or zero residues cannot
use this argument.

### A single ring coefficient

Let \(F=4x^2\) and \(G=3y^2\) be positive clipped
unary terms with \(x,y\) odd. At every accepted pair
\[
 \lfloor F/S\rfloor-\lfloor(A-G)/S\rfloor
                   =(F+G-A)/S=W\sum_j e_j\Delta_j.          \tag{2}
\]
This is exact because \(F\equiv A-G\bmod S\). Either
side of the difference can be computed without the
other coordinate. Only \(t+1\) bits at positions
\(d+1\) through \(d+1+t\) of each integer are required
for the weights, using mathematical floor for negative
inputs. The ordinary mask at a requested label set
\(\mathcal E\) is
\[
         \mathcal M(z)=\sum_{e\in\mathcal E}z^{-m e\cdot\Delta}.
\]
On the full grid this is a product of 23 binomials.
On an affine half keep the two partial sums indexed
by the running affine bit, exchanging them at a selected
shift in its translated contribution.

Use the dual-number ring over \(\mathbb Z/Q\), with
\(\epsilon^2=0\). A single scalar output is
\[
 \begin{split}
 D=[\epsilon z^A]\ &\mathcal M(z)
 \left(\sum_x z^F\{1+\epsilon(2^t+\lfloor F/S\rfloor)\}\right)\\
 &\hspace{12mm}\cdot
 \left(\sum_y z^G\{1-\epsilon\lfloor(A-G)/S\rfloor\}\right)
               =2^t R+WM\pmod Q.                            \tag{3}
 \end{split}
\]
Ordinary clipping to \(0<F,G<7X/8\) suffices with
integer Laurent exponents. The [alias-free periods](prime_cache_period.md)
also suffice subject to their respective local filters
and normalization. Equation (3) uses two ordinary weighted
products if expanded. Equivalently take the \(A\bmod S\)
section of the unweighted integer norm series with index
\((N-A)/S\), shift the index up by \(2^t\), apply the
Euler derivative to **that source**, and read the
coefficient at \(2^t\) after multiplying the unweighted
mask with exponents \(-W e\cdot\Delta\). For a cyclic
section this derivative is well defined modulo \(Q\)
when the cyclic length is divisible by \(Q\), as it is
at the stated dyadic lengths. Differentiating the entire
masked product would discard the address moment.

Since \(P,W\) are odd, the one ring output
\(-P W^{-1}D\) is \(B+2^tR\bmod Q\). First lift
\(B\) using its known interval, then subtract it before
testing bit \(t\). This recovers the count parity even
with negative remainders. Neither an overflow flag nor
a second coefficient is necessary. The probability of
a draw violating the input cap is debited regardless of
what its decoder returns.

## Transfer at every real frequency

Start with independent primes in both pools. Let \(T_b\)
denote the size of the low prime pool. For a nonzero
centered \(f\bmod Q\), put \(\alpha=f/Q\) and let \(h\)
be the centered residue of \(fQ^{-1}\bmod r\). Given
\(r\), multiplication by \(Q\) permutes the nonzero
residues, so \(\rho\) is uniform there. With
\({\rm e}(u)=\exp(2\pi i u)\) the mean over the rounding
coin at this \(\rho\) is
\[
 (1-\rho/r){\rm e}((h-\alpha)\rho/r)+
  (\rho/r){\rm e}((h-\alpha)(\rho-r)/r).
\]
Summing over \(\rho=1,\ldots,r-1\) gives the triangular
weights \(1-|j|/r\) on \(0<|j|<r\). Consequently the
conditional bias is exactly the real number
\[
 \frac r{r-1}
 \left|\frac1r\sum_{j=0}^{r-1}{\rm e}((h-\alpha)j/r)
 \right|^2-\frac1{r-1}.                                     \tag{4}
\]
Stochastic rounding squares the decay of the geometric
sum. For \(h=0\) the squared magnitude is at most one.
For other \(h\) use
\(1/(4(|h|-1/2)^2)\), since \(|h-\alpha|\le r/2\).
The sum of this envelope over the integers is
\(1+\pi^2/4<3.47\).

For each fixed \(h\), the prime must divide the nonzero
integer \(f-hQ\), of magnitude below \(2^{t+b+2}\).
At most 26 primes greater than \(2^b\) can divide it,
since \(t+b+2=25b+30<27b\). Thus the absolute cyclic
bias is at most
\[
    \max\{2^{-b},\ (1+2^{-b})(1+\pi^2/4)26/T_b\}
                \le \max\{2^{-b},91/T_b\}.                  \tag{5}
\]
The cyclic difference at zero vanishes. This uses the
positive and negative parts of (4) separately.

To transfer to any real \(\xi\), compare the high
sampler to uniform on \([0,J)\) at frequency \(Q\xi\).
The [original independent high-prime comparison](prime_cube_wheel.md)
costs at most \(2^{-42}\). Its divisor bounds involve
the upper bit length of \(J\), and \(J\) here is still
greater than \(2^{k-600}\), ample for the smoothing
and boundary inequalities. Next choose the nearest
integer \(h_0\) to \(Q\xi\) and write \(\eta=Q\xi-h_0\).
The difference of the two low characteristic functions
changes by at most \(4\pi|\eta|\) relative to \(h_0/Q\).
The uniform high factor has modulus at most
\(\min(1,1/(2J|\eta|))\) for \(\eta\ne0\).
Hence the real-frequency discrepancy with a uniform
shift on \([0,QJ)\) is at most
\[
                  \varepsilon_b=2^{-42}+2\pi/J+
                        \max\{2^{-b},91/T_b\}.              \tag{6}
\]
There is no factor for the number of low residue classes.

### Physical probabilities and costs

Under Dirichlet GRH the uniform integer law on
\([0,QJ)\) has the same [joint moment bounds](prime_project_arms.md)
as before, because \(QJ\ge K/2\) and \(mQJ\le X/256\).
Use the [three-count payoff](prime_cache_sums.md)
\(g(1)=g(2)=1,\ g(3)=3/4\), zero elsewhere. For the
actual integer count \(Z\), represent \(g(Z)\) by
integrating
\[
 {\rm e}(\theta Z)
 \bigl({\rm e}(-\theta)+{\rm e}(-2\theta)
                   +\tfrac34{\rm e}(-3\theta)\bigr)
              \qquad (0\le\theta\le1).
\]
The first factor separates over the two halves for
each shift. The integral of the magnitude of the
parenthesis is at most \(\sqrt{41}/4\) by Parseval.
Consequently the 23 replacements cost at most
\(23\sqrt2(\sqrt{41}/4)\varepsilon_b<53\varepsilon_b\).
Charge \(\binom{23}2/T_b\) for low prime collisions.
All other previous sampling and distance charges still
fit \(2^{-30}\), even counting the new rejection loops.
For example propose uniform integers in the low interval
and use exact trial division through the square root.
The [prime-count bounds](quadratic_line_radius_strip_square_budget.md)
give
\[
 T_b>\frac{2^b}{\log 2}
       \left(\frac2{b+1}-\frac{1.25506}b\right).
\]
Each prime proposal succeeds with probability above
\(1/64\). Cap at \(2^{13}\) attempts per low prime,
and 512 trials per uniform numerator or rounding coin
using rejection from \(b+1\) bits. The latter draws
each have acceptance at least one half. A failure of
any capped draw aborts that sample. This permits
direct accounting without assuming independence of
mark multiplicities.

Start at the uniform six-moment floor .5665166830,
subtract .002002 for execution, .000000858 for ordinary
marks and \(2^{-30}\) for the small allowances. The
result exceeds .5645138. Subtract \(2^{23-b}\),
\(53\varepsilon_b\) and \(253/T_b\) as above.
The following rational outward comparisons use the
unrounded bounds in the last two columns except where
rounding up \(\varepsilon_b\) is indicated.

| \(b\) | Lower \(T_b\) | Upper \(\varepsilon_b\) | Bits per call | Two calls, bytes | Floor above |
|---:|---:|---:|---:|---:|---:|
| 27 | \(2^{22}\) | .00002170 | 677 | 170 | .50080 |
| 28 | \(2^{23}\) | .00001086 | 701 | 176 | .53265 |
| 32 | \(2^{26}\) | .00000136 | 797 | 200 | .56248 |
| 40 | \(2^{34}\) | .00000000531 | 989 | 248 | .5645058 |

The labels still supply \(2^{23}\) distinct candidates
and the same one-primary and alternate replay arithmetic.
All claims use zero prior exclusions and exact replies.
The total acquisition allowance remains 17,026,668 to
18,361,533 seconds, including new setup and memory work.
The low draws require 23 additional primes of at most
41 bits and two uniform integers per shift. One small
reduction of \(Q\bmod r_j\) and an exact division obtain
each \(L_j\). The decoder requires the short product \(P\),
one inverse of \(W\bmod Q\) and 23 inverses at the low
primes, then two scalar corrections and reductions.
All these decoding operands have fewer than 2,100 bits,
after taking the indicated small residues.

For the compact high mask let \(P'=\prod r'_j\),
\(R'=8X/S-CWQJ\), \(h'_j=(P'/r'_j)b'_j\). Then
\[
 P'm\Delta_j=8Xh'_j-SD_j,\qquad
 D_j=(P'/r'_j)\{b'_j R'+WQ(CJb'_j\bmod r'_j)\}
                                          -P'W L_j .
\]
Here \(0\le R'<CWQ\) and \(|D_j|<2WP'Q\).
The setup uses one powering modulo \(CWQP'\), taking
the quotient and remainder by \(CWQ\) to obtain
\(J\bmod P'\) and \(R'\). Signed offsets cost at most
\(t+1\) extra magnitude bits each over the old bound.
No individual \(N_e\) or unary series needs to be
expanded to prepare the mask. Recovering one candidate
still allows exact division by \(P'\) as before.

## A bit lower bound for dyadic linear replies

Consider one scalar linear moment
\[
                  a_0 R+\sum_{j=1}^n a_j C_j\bmod2^u,
\]
with arbitrary fixed integer coefficients. Suppose it
must recover the tag XOR at \(R=2^b-1\), even only on
multisets with one odd tag. Every vector
\(C\in[0,2^b-1]^n\) is possible: take one tag \(C\bmod2\)
and \((R-1)/2\) pairs of tags with column counts
\(\lfloor C_j/2\rfloor\) before duplication. These
columns can be set independently. Subtract the known
constant and group vectors by their residue.

At a fixed residue, the decoder determines every low
bit. Subtract their contribution and halve. The smaller
count vector has at most **two** possible residues modulo
\(2^u\), since halving was determined modulo \(2^{u-1}\).
The decoder still applies to each of them because every
smaller vector is also admissible at the same fixed \(R\).
Iterate. Each residue therefore has at most \(2^{b-1}\)
preimages. Counting all \(2^{nb}\) vectors gives
\[
                      u\ge (n-1)b+1.
\]
The bound is attained with \(a_j=2^{b(j-1)}\) for
\(1\le j\le n\), reading only the low bit of the final
field. This sharpness concerns the decoding problem,
independently of how those shift residues are obtained.

If the same linear response also has to recover \(R\bmod2\)
and the XOR for every multiset with \(0\le R<2^b\),
halving preserves the constraints \(0\le C_j\le R\).
The same preimage bound applies, now to at least
\(\sum_{R<2^b}(R+1)^n>2^{(n+1)b}/(n+1)\) input vectors.
Thus \(u>nb+1-\log_2(n+1)\). At \(n=23\) this requires
at least \(23b-3\) bits, or 618 and 733 at \(b=27,32\).
This lower bound allows nonlinear decoders, but concerns
universal single linear moments. An ordinary binary field
vector with independently specified component weights or
a method specific to the actual distribution of norm
counts has different hypotheses.

All results here are analytic. The small ring avoids
high endpoint sums and stores a full response to each
adaptive call. It still requires a way to extract the
coefficient in (3) at the stated cost. A direct convolution
or independent listing of the clipped unaries exceeds
that budget by the [input and rank estimates](prime_cache_rank.md).
No production timings or prime tests were performed.

## A 45-bit spacing with exact binary unary weights

A different grid permits the two summands of (2) to
stay binary after a fixed local recoding. It avoids
integer count reconstruction, so it needs no cap or
Markov charge. The [binary phase construction](prime_moment_identity.md)
gives a comparison using leading coordinate bits on
the original random shifts. Here a guard bit handles
the subtraction exactly using middle bits.

Keep \(d,S,W,m,K,A\) unchanged. Put \(Q=2^{45}\),
\(J=\lfloor Y/Q\rfloor\), and use the same 103-bit
high sampler on \([0,J)\) as above. For \(0\le j<23\)
set
\[
       \Delta_j=Q U_j+4^j,\qquad
       E_e=\sum_j 4^j e_j\in[0,Q).
\]
Indeed \((4^{23}-1)/3<2^{45}\). All \(2^{23}\)
tags have distinct low residues. The upper shift and
label bounds hold since \(4^j<Q\) and \(QJ\le Y\).
For each first and second unary term independently
form the 45-bit words
\[
 p=W^{-1}\lfloor 4x^2/S\rfloor\bmod Q,\qquad
 q=W^{-1}\lfloor(A-3y^2)/S\rfloor\bmod Q .
\]
Exactly at a true representation, \(p-q=E_e\bmod Q\)
by (2). Write \(p_i,q_i\) for bits starting at zero.
In the binary field one then has
\[
 \boxed{\quad e_0=p_0+q_0,\qquad
 e_j=p_{2j}+q_{2j}+(1+p_{2j-1})q_{2j-1}\quad (j>0).\quad}       \tag{7}
\]
In fact at a boundary \(B=4^j\) the difference of
the lower words modulo \(B\) is at most \((B-1)/3\).
If there is a borrow then the actual difference
of those lower words is less than \(-B/2\). The
upper bit of the first lower word is zero and that
of the second is one. Conversely that bit pattern
always gives a borrow. This proves (7) for all
representations including those of composite labels.
For a negative control on unguarded consecutive
digits, \(p=0,q=1\bmod4\) gives lower difference
\(-1\) at \(B=4\) with both top bits zero. The
allowed spacing excludes this difference because
its residue \(3\) exceeds \((B-1)/3=1\).

Use a 46-dimensional binary algebra on
\(1,K_0,\ldots,K_{22},I_1,\ldots,I_{22}\), with
\(I_j^2=K_j\) and all other products of
nonconstant basis vectors zero. Associativity
follows from vanishing triple products. Use the
following unary weights in the single coefficient
at \(A\) of the ordinary mask times the norm product:
\[
 \begin{split}
 U(p)&=1+\sum_{j=0}^{22}p_{2j}K_j+
                  \sum_{j=1}^{22}(1+p_{2j-1})I_j,\\
 V(q)&=1+\sum_{j=0}^{22}q_{2j}K_j+
                  \sum_{j=1}^{22}q_{2j-1}I_j .
 \end{split}
\]
The constant component returns parity. The \(K_j\)
components give all 23 XOR bits. Only those 24
output bits are requested from each coefficient.
The adaptive query changes the ordinary tag subset,
so two outputs together take 48 bits. A full-mask
first call and an affine-mask second call both use
the same 46-dimensional algebra and unary inputs.
The 45-bit low word for the second input must use
the floor of the difference, including the borrow
below bit \(d+1\). Reading just the two middle
blocks separately and subtracting them would miss it.

There is an exact restriction on such binary splits.
Suppose the entire difference code is to hold at
every \(p,q\) with \(p-q=E_e\bmod Q\), and a binary
linear bit of the address is a sum \(f(p)+g(q)\).
The zero address forces \(f=g\). The address of
displacement one then forces \(f(q+1)+f(q)\) to be
constant on the cycle. Thus only the least-significant
bit can occur in this way. In a formula for the vector
of the form \(f(p)+g(q)+\sum_\ell c_\ell a_\ell(p)b_\ell(q)\),
each linear form annihilating every \(c_\ell\) must
be a multiple of that one bit. At least 22 independent
cross-term vectors are required. Equation (7) attains
this bound. This proof is for the full difference
code, not for a restricted set of realized endpoints.

### Why the fixed low digits preserve the physical floor

A uniform-frequency estimate for an individual
\(\Delta_j\) on \([0,Y)\) would fail with fixed low
bits. Instead condition on \(a_0=a\bmod Q\). The
remaining anchor \(a'=(a-a_0)/Q\) is uniform below
\(K'=K/Q=2^{k+405}\), and the tags have the form
\[
 N_e=A_0+m(a_0+E_e)+mQ(a'+e\cdot U).
\]
The new slope \(mQ<2^{k-412}\) has exactly the
old prime support, and every constant is still a
unit there. The high shift interval has
\(K'/2\le J<K'\). The [independent image-box proof](prime_cube_seven.md)
uses the same binary columns and fixed row offsets,
now with shortest side at least \(2^{k+404}\) and
box side \(2^{k+120}\). The determinant and GRH
endpoint errors are unchanged. The relative volume
error is below \(1401\cdot2^{-284}\); all enlarged
endpoints lie between \(X/2\) and \(X\). Thus the
same \((1\pm2^{-25})p^r\) independent bounds apply.

For the [split sieve](prime_cube_joint.md) off the
wheel, the differences in the original step units
are \(D=E_e-E_f+Q\sum_i(e_i-f_i)U_i\). These are
nonzero at distinct tags. For any off-wheel divisor
\(v\) a separating high shift gives
\(\Pr(v\mid D)\le1/v+1/J\) since \(Q\) is a unit
there. We have \(|D|<24QJ\); replacing the tail
\(\sqrt{24/J}\) by \(\sqrt{24Q/J}\) still leaves
the Hölder bound below 1.012. The per-interval sieve
error with \(J\ge2^{k+404}\) is below \(2^{-2600}\)
even at group size four, using
\(2\cdot83047000+6\cdot26-k-404<-2600\).
Consequently the original factors 1100 and 200000
for dependent four- and six-sets suffice. The circuit
counts depend only on the tags.

Each high-shift comparison now uses the original
real-frequency bound \(2^{-42}\) on the \(U_j\) and
the high anchor of length \(K'\), with the constants
\(m(a_0+E_e)\) frozen. The same Parseval price applies.
Average over \(a_0\) before charging the ordinary
extra marks and proof distance; the original anchor
then runs over all \(K\) values at each fixed grid.
Thus the original [pre-cap floor](prime_cache_sums.md)
**above .56451382** applies under the same conditions
with no change to \(d\), the proof path or the budget.
The compact mask formula above uses \(L_j=4^j\)
and at most 45 further magnitude bits. No low-prime
sampler is needed for this version.

This version reduces the arithmetic to binary
coordinates and fixed 45-bit inputs to (7). The
time to produce their masked norm coefficient is
still unknown. The full extraction, including the
second mask, must fit the earlier 17,026,668 to
18,361,533 seconds. No cost reduction for generating
the actual norm terms follows just from the bit count.

