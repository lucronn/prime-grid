# How much of the binary cycle can vanish at one?

## Protocol · 2026-12-20

Start with the [dyadic reader](prime_norm_cyclic_guards.md)
and \(R=2^{H-25}\) in normalized degrees. Try to
make its Hasse coefficient accessible by removing
a long zero prefix in the expansion at one.
Three independent tests address the actual clips,
arbitrary weights, and the required output.

* A prime-researcher predicts that the order at
  one of an interval of exponents
  \(P(j)=(aj^2+bj)/2\), \(a,b\) odd, is
  \(({\rm low}(h)+{\rm low}(C))/2-1\), with
  \(h\) the length, \(C\) the doubled central
  derivative, and low the largest dividing power
  of two. Include reversed valuations and exact
  cancellation. Compare a direct Pascal transform
  with the formula on all lengths through 48 and
  left endpoints from −32 to 32 for \(a=1,3,5\),
  \(b=-3,-1,1,3\). Test a false formula dropping
  the center. Use the actual normalized and raw
  Euler factors with and without power-of-two
  padding. For \(k=6,8,10\) test lengths
  \(2^6,2^8,2^{10}\), strides 1, 2, 12, 24, 64,
  512, odd dilations 1, 3, 11 and shift 17. Use
  the physical reciprocal polynomial reduced at
  these small cycles. Check padding contains the
  clip separately from its possible new aliases.
* Allow arbitrary weights and a nonempty mask
  with at most \(2^{22}\) terms. Use injectivity
  of each unary in a short dyadic ring and the
  order bound for a sparse mask. Try sums with
  a shared unary. For sums with unrelated weights
  but the original unshifted quadratic supports
  and every address shift in the physical mask,
  try to force a zero in every residue class
  by the squared guards and one fresh prime.
  Verify the mask inequality on every binary
  word through length 16, equality cases,
  common-factor sums and an actual small CRT
  example. Treat an identically zero product
  separately. Reject a material gain from high
  vanishing alone whenever the remaining span
  exceeds \(2^{67}\) binary positions.
* For arbitrary products let \(G={\rm low}(s/96)\).
  Test whether a terminal span of \(41G\) can
  supply a true 43-lag word on either nonempty
  row with probability .50. Allow selection of
  which row after seeing the labels for this
  upper bound. Use the exact impulse counts
  for the two binary difference tests, then
  independently bound using the circle fourth
  moment. Include arbitrary prime sets of size
  three or above and every ordinary composite
  discrepancy. For span \(42G\) test the .002
  per-reply requirement on one fixed row.
  Exhaust small binary tapes in the cyclic
  ring to check the forced equations. Keep
  general nonlinear decoding outside this test.

Use the previous candidate population, proof and
independent replay costs. One low-priority M4
thread and small offline controls only. Keep
measured timing separate from physical projections.

## Result

For the actual normalized factors, exact vanishing
at one saves at most a negligible fraction of the
cycle except on a vanishingly small set of slopes.
Even if one allows unrelated replacement products,
a terminal span at most \(41G\) can supply all 43
correct consecutive lags on a prime-containing row
with probability at most **.46509703 across both
rows**. This upper bound includes all higher prime
counts and every ordinary composite discrepancy.

### Exact valuation of a clipped unary

Let \(v\) denote order at \(y=1\) over the binary
field and \(l(t)=2^{\nu_2(t)}\) for nonzero signed
integers. Work first with Laurent polynomials,
then cap \(v\) at the dyadic ring length \(R\).
For integers \(a,b\) odd, an interval \([u,u+h)\),
\(h>0\), put
\[
 P(j)=j(aj+b)/2,\qquad C=a(2u+h-1)+b .
\]
A prime-researcher derived
\[
 v\left(\sum_{u\le j<u+h}y^{P(j)}\right)
 =\begin{cases}
 \infty & C=0,\\
 (l(h)+l(C))/2-1 & C\ne0.
 \end{cases}
\]

Indeed modulo a power of two \(q\) the equal
fibers of \(P\) are the pairs \(j,-b/a-j\)
modulo \(2q\). The factors of
\(2(P(i)-P(j))=(i-j)(a(i+j)+b)\) have opposite
parity. If \(l(h)=l(C)=q\), reflection exchanges
the two halves of a full period starting at \(u\),
since \(-b/a=2u-1\bmod2q\). Complete periods
cancel and the remaining half visits every residue
once. Its sum modulo \(y^q+1\) is \((1+y)^{q-1}\).

If \(l(h)<l(C)\), pair the two ends of the actual
interval. Each exponent difference is an odd
multiple of \(C/2\). Divide by \((1+y)^{l(C)/2}\).
Modulo that same power the result is the first
half-interval sum. Its two low powers are both
\(l(h)/2\), proving the claimed order. Exact
reflection at \(C=0\) cancels everything. For
the reversed inequality choose a dyadic \(q\)
larger than both low powers. Extend the left end to
\(u'\le u,\ u'=1-b/a-u\bmod 2q\). The added
interval cancels by reflection modulo \(y^q+1\).
The new length is \(C/a\bmod2q\) and the new
center \(ah\bmod2q\). This swaps the low powers,
and the answer is below \(q\).

For the natural pentagonal clip \(P(j)=j(3j-1)/2\)
the endpoint sum is zero or one. The order is zero
for odd length and \(l(h)/2\) for even length.
The raw factor with degrees \(4P(j)\) has four
times this order. The triangular prefix has order
\(l(h)-1\). The normalized \(8t^2+3t\) has this
same order on every interval, since its odd
difference quotient makes it a permutation modulo
every dyadic power. Odd dilation and a monomial
shift preserve order.

Here \(g=s/96,\ G=l(g)\). The address factor
\(L(y^g)=(1+y^{(n+2)g})/F(y^g)\) adds exactly
\(G\) since \(F(1)=1\) and \(n+2\) is odd.
All three orders add before truncation. Except
for a slope fraction \(2^{-74}\), \(G\le2^{d-4+73}\)
by the uniform slope law. With \(T=2^k\) even
padding to the intervals
\[
 h=T/4,\quad u=(2-2h)/3,\quad
 [u,u+h),\quad [-T/16,T/16)
\]
gives only \(3T/8-2+G\). Both contain the natural
clips through \(511T^2/(512\cdot96)\), by evaluating
the quadratics just outside the endpoints. The
first has \(C=-h\). This is a test of vanishing
even granting new spill guards for the enlarged box.

### Arbitrary weighted and shifted inputs

With both coordinates of magnitude below \(2^k\),
the first quadratic is injective modulo \(2^{k+2}\)
by the same two-factor identity. The second is
injective modulo \(2^{k+1}\). Thus each nonzero
weighted unary has order below the corresponding
period, even after an odd dilation and a translation.

For a nonzero mask of at most \(w\) cyclic terms
put \(m=2^{\lfloor\log_2 w\rfloor}\le R\).
Order at least \(R-R/m\) implies invariance under
translation by \(R/m\), by multiplying by
\(1+y^{R/m}\). There are \(m\) identical blocks,
so each must contain exactly one term. This gives
order exactly \(R-R/m\), attainable by an equally
spaced comb. At \(w=2^{22}\) the remaining span
of a product with two weighted unaries is therefore
greater than \(R/2^{22}-2^{k+3}\).

The second prime-researcher extended the argument
to \(B\sum_{j\le r} A_j M_j\) with a shared unary
\(B\). Choose a power \(D\) making each \(A_j\)
injective on low keys. For each low key the high
fiber of the sum has at most \(rw\) terms. If the
minimum nonzero fiber order is \(a\), the order
of the sum lies between \(Da\) and \(Da+D-1\).
Indeed the first high coefficient is a nonzero
polynomial of degree below \(D\) in the low
variable. For \(m=2^{\lfloor\log_2(rw)\rfloor}
\le R/D\) the product thus has order at most
\(R-R/m+D-1+v(B)\).

There is also a bound **without any rank restriction**
on weights on individual triples from the original
two clips and mask ages \(0\le j\le n+1\). Let
\(M\) be the product of the paired guard squares
in the [dyadic construction](prime_norm_cyclic_guards.md),
so \(M<2^{13154338}\). Pick a fresh inert wheel
prime \(p\) above the last guard and \(n+2\).
Take \(w_0=X/2^{40}\).
For an index \(e\in[I-w_0,I)\) impose
\(96e+31=A_0\bmod M\), with \(I\) the larger
normalized endpoint. Every nonzero turn of
\(e-jg\) is empty. Indeed \(I<tR,\ t=348160\),
and \(2I-e+(n+1)g<I+w_0+(n+1)g<(2t+1)R\)
by the [sampler bounds](prime_norm_cyclic_guards.md).
For the central turn require \(96e+31=0\bmod p\).
Since \(p\mid s\), at most \(n+2<p\) lifts
modulo \(p^2\) make any shifted label divisible
by the square. Choose another lift. This kills
the entire central turn by inertness. For **each**
residue modulo \(D=2^{H-40-13154338-50}\)
these constraints have a solution in the stated
interval, since \(DMp^2<w_0\). Thus every class
has a zero. Order at least \(R-D\) would imply
period \(D\) and an identically zero product.
A common odd dilation or shift preserves this
conclusion.

### An obstruction using only the requested answers

Suppose the returned lags are literally read
from a cyclic word of order at least \(R-cG\).
Multiplication by \((1+y^g)^c\) annihilates it.
For \(c=41\) the first 43 consecutive lags obey
two independent binary equations, consecutive
shifts of the 41st difference. For the actual
reciprocal mask the two-bit images of singleton
ages have counts
\[
   1047138,\quad1048366,\quad1048365,\quad1050434,
\]
starting with the zero image. This follows by
XORing the shifts selected by the binary digits
of 41 and their successors. A singleton must
have zero image, and a pair must have equal
images. The number of allowed distinct pairs
is the sum of the four binomial counts,
2,199,022,914,139.

As an independent upper check use the [circle
projection](prime_norm_one_index.md). Write
\(a=2^{22}+1\). The preimage of the two equations
in the field has codimension two. At most
\((a+3\cdot92701)/4\) singleton tags lie in it.
The transform of the distinct-pair set is
\((K_0^2-a)/2\) at each nonzero character with
circle transform \(K_0\), since the ordered
self-convolution has \(a\) diagonal terms at zero
and two for every distinct pair sum. Using
\(|K_0|<92705\) gives at most 2,202,245,038,360
distinct pairs in that preimage.

With \(s_0,b_0\) admissible single and pair counts,
the chance of a genuine nonempty row meeting both
equations on either draw is at most
\[
 2\left(s_0V/L+b_0C_*/L^2+
           \binom n2 C_*/(3L^2)+n\epsilon/L\right).
\]
Here \(L=2^{21}, V=.2811039304, C_*=.0790194197,
\epsilon=8.4\cdot10^{-9}\) are the [shared-row
constants](prime_norm_shared_phase.md). Three
or more primes consume at least three pairs.
Apply the averaged pair bound and union over
rows. The exact mask gives .46509703 rounded up,
the Fourier check .48423695. The allowance for
composite discrepancies is included.

For \(c=42\) one equation is forced, the sum
of the previous two. Exactly \(r=2096731\)
positions affect it. The probability of an odd
prime count among these on one fixed row, after
charging ordinary discrepancies, is at least
\[
        rU/L-r(r-1)C_*/L^2-n\epsilon/L>.20205979
\]
by the elementary odd-count minorant and
\(U=.2811038975\). Thus a word confined to that
span cannot meet the .002 error requirement.
These tests concern exact lag outputs from the
same word, including adaptive choices of its
contents. Other decoding rules require their
own success analysis.

### Replay and price

The [replay](prime_norm_cyclic_order.py) checked
37,440 intervals including 144 exact cancellations.
Using length alone failed 12,450 times. It matched
486 full products including 120 truncated zeros,
independently confirming the agent's results,
65,808 sparse words with 56 equality cases,
197,424 difference identities and 256 shared
sums. In the small CRT test the four holes
343, 3368, 6393 and 9418 miss the entire
6,449-site union at period 16,384. The fresh
prime is eleven and five guards turn one.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_cyclic_order.py
~~~

Three M4 runs used 1.72 CPU seconds and 1.94
summed wall seconds, peak RSS 57,819,136 bytes.
No GPU, cloud, target labels or holdout use.
Keep the [dyadic budget](prime_norm_cyclic_guards.md)
of 16,082,413–17,631,792 seconds including all
remaining costs after both proof paths, with
zero prior exclusions and the same GRH and
hardware assumptions. The span alone gives no
cost lower bound for a sparse or implicit read.
