# The full odd dyadic box on a Proth line

## Protocol · 2026-12-18

The [original construction](quadratic_line_cubes.md)
allows a single base but still charges possible
factor-sum reconstruction. Try to make the known
power of two exceed the square root of the number
and use the consecutive moduli \(A,A+1\) to isolate
the group coefficient.

Keep \(k=83048208,\ K=2^k,\ X=2K^2,\ A=X-1\).
Let \(L\) be the product of primes \(q\le2^{20}\)
with \(q=1,7\bmod8\), \(Z=KL\) and
\(R=2^{k-\lceil\log_2 L\rceil-6}\). Use
\(t=t_0+18i,\ Zt_0=2\bmod9,\ 0<t_0<18\) odd,
\(0\le i<R\). The number is
\[
 N_i=A^2-2Z^2t^2=1+X(X-2-L^2t^2).
\]

* Verify size, supply, the wheel and deterministic
  sign \(2^{(N_i-1)/4}=-1\bmod N_i\) at primes.
  Prove sufficiency by the full two-part of the order.
  Check whether a discriminant or gcd is needed.
  Compare with the classical Proth test at base two.
  Keep the unverified density separate. Test the
  broad mean range .87 to 1.05 per \(W=2^{23}\)
  and 23 calls. Price proof, replay, seeds, all
  visits and setup on the same T4 assumptions.
* Transfer the [inverse-square difference argument](quadratic_line_differences.md)
  to the shorter index interval. Use the retained
  split count below 45,000 and log wheel below
  800,000, subject to independent verification.
  Charge small square parts with roots above \(2^{20}\)
  and use only primes above \(2^{25}\) in the
  cofactor sieve. For large square parts raise the
  shift to \(P=2^{32000000}L^2\) and keep
  \(H=2^{30000000}\) translations. Try 20 bits
  of partitioning, the same 80-million valuation
  cutoff, 9-million transition and 4-million
  modulus reduction. Check all inequalities and
  require ordinary contamination below .0004 per
  \(W\). Include singular and imprimitive cases.
* Use the whole odd box \(0<x,y<X\) in the
  [positive series](quadratic_line_fourth.md).
  Require \(x^2+8y^2=1\bmod X\), then project
  its high word to the required class modulo
  nine. Fold that word modulo \(A\). Predict no
  alias on any index. Construct all four roots in
  \(x\) per odd \(y\) by a dyadic lift, count
  the surviving pairs, and test any compression
  before acquiring the individual labels.
  Compare with dropping the mod-nine projection,
  using only one lift and folding both complete
  square sums before filtering. Charge partners,
  discarded cells, repeated positions and recovery.
* Check all odd dyadic boxes at exponents
  \(k=2,\ldots,6\) against literal enumeration
  at small sizes and an independent enumeration of
  \(x^2+8y^2=N\). Use all positive slopes of
  \(Z=K\) and \(7K\) with the required first
  term when they fit. Test the sign on all such
  positive labels at \(k=6,12,18\), restricting
  to the first and last 32 when a line exceeds 64.
  Test any singular example separately. Use actual
  parity retrieval by binary affine scans on these
  tables, checking every nonempty subset on tiny
  address fields. Direct primality and ideal-count
  controls use only small arithmetic examples.
  No new holdouts or target powers.

Use one low-priority thread. A shorter identity and
lossless projection alone earn no discovery discount.
Require an affordable way to obtain its value.

## Candidate and certificate

There are 41,003 split primes in the wheel. The
[interval quotient sieve](quadratic_line_square_tail.md)
gives \(\log_2 L=755449.61765832646829257830\)
within \(5\cdot10^{-21}\). An independent
[direct census and pricing](quadratic_line_proth_density.md)
finds the same bit length \(h=755450\), \(t_0=13\)
and index width \(I=k-h-6=82292752\).
Write \(s=Lt,\ d=Ks\). Then
\[
 0<d<18K^2/64<K^2/2,\qquad
 2K^4<N_i<4K^4,\qquad (4k+1)\log_{10}2>99999999 .
\]
The \(2^I\) labels decrease strictly. Any odd prime
dividing \(A\) splits two, since \(2K^2=1\) there.
An inert prime dividing \(N_i\) would divide both
\(A,d\). The [divisor census](quadratic_line_window.md)
gives \((A,L)=1\), so the split primes in the wheel
also miss every label. We use its stronger result
that all prime divisors of \(A\) exceed \(2^{25}\).

Here \(6\mid k\), \(A=1\bmod9\), and \(d=2\bmod9\).
Hence \(N_i=2\bmod9\), a nonsquare. The high word
\(j_i=X-2-s^2\) is odd and in \((0,A)\).
A proper odd power would require a base congruent
to one modulo \(X\), already too large since the
odd power map permutes the dyadic units.

For **every** index the following is a deterministic
test, including when the input is imprimitive.
\[
          N_i\ \text{prime}\quad\Longleftrightarrow\quad
          2^{(N_i-1)/4}=-1\bmod N_i .
\]
At a prime \(A,d\) are units. The odd part of \(d\)
sees the square \(A^2\) and two is a quadratic
residue modulo \(N_i\). Reciprocity gives
\((d/N_i)=1\), \((A/N_i)=(-2/A)=-1\).
Euler's criterion at the square root \(A/d\) of
two proves necessity. Conversely on a pass the
order of two at every prime factor \(q\) has
two-part \(X/2\). Then \(q=1\bmod8\), so two is
a square and its order divides \((q-1)/2\). Thus
\(q\ge X+1>\sqrt{N_i}\). This rules out every
composite on the pass itself. It removes the
[discriminant step](quadratic_line_cubes.md).
The usual half-exponent Proth test has a guaranteed
witness at base three since \(N_i=5\bmod12\).
The same half exponent at base two would miss
every prime.

## One complete dyadic box

For each odd \(0<y<X\) take
\[
 a+2a^2=-y^2\bmod X/8,\quad 0\le a<X/8,\qquad x_0=1+4a .
\]
The derivative is odd, so the lift from modulo two
is unique. The four \(x\)'s are
\(x_0,X-x_0,x_0+X/2,X/2-x_0\).
Indeed the required square is \(1-8y^2\bmod X\),
and equal odd squares have bases congruent up to
sign modulo \(X/2\). This yields exactly \(2X\)
ordered cells. Including \(x=A\) or \(y=A\) is safe
since every desired norm is strictly below \(A^2\).

For each cell write \(j=(x^2+8y^2-1)/X\).
Keep the cell only when \(1+Xj=2\bmod9\) and
increment its binary coefficient at \(j\bmod A\).
For any desired slot read at
\[
                   j_i\bmod A=-1-s^2\bmod A .
\]
Indeed \(0\le j\le 9X-18+8/X<9A\). Since \(X\)
is a unit modulo nine, equality of the retained
residues forces \(9\mid j-j_i\). Also
\((9,A)=1\), so \(j=j_i\). This projection has
**zero** alias error without a further mask.
For a group query take the XOR of these coefficients
with their full multiplicities.

By the [odd-coordinate sign law](quadratic_line_fourth.md),
all positive solutions at any one label agree on
the parity of \(y\), and primes have odd \(y\).
Here every content divisor splits two. The positive
count without the restriction has parity
\(\tau(N_i)/2\bmod2\). Thus the retained bit detects
every prime and a composite hit requires \(N_i=pw^2\)
with \(p\) prime and \(w>1\).

The order of the filters matters. Over characteristic
two, modulo \(z^A-1\), the complete odd-coordinate
square sum through \(A\) is \(1+D\), where \(D\)
uses one representative per nonzero opposite pair.
Since two is a square modulo \(A\), \(D^2=D\).
The unrestricted product \((1+D)^9=1+D\) vanishes
at every prime slot. Indeed \(N_i=-s^2\bmod A\)
there with \(s\) a unit, and \(A=3\bmod4\) precludes
a square root of \(-1\). This also explains the failure
of the [unfiltered cyclic fold](quadratic_line_gauss.md).

## Finite false-hit charge

The following changes transfer the
[reduced square proof](quadratic_line_square_tail.md)
and [inverse-square differences](quadratic_line_differences.md).
They bound the frequency of composite marks on the
complete family independently of its prime density.

Partition by \(g=(A,t)\). A hit \(N_i=pw^2\)
forces \(g\mid w\), including \(p\mid g\). The
old \(g>2^{256}\) bound \(2^{-110}+2^{-256}\)
per position holds because the same \(A\) has
\(\sum_{q\mid A}1/q<E=.00003714\),
\(\omega(A)<3560040\), and \(\tau(A)/R<2^{-256}\).
For retained \(g\) use \(A_g=A/g,\ X_g=X/g,\ t_g=t/g,\ m=w/g\).
Then \(A_g^2-2Z^2t_g^2=pm^2,\ (m,A_gZ)=1\).
Count over the containing progression in \(t_g\)
of step 18 with length \(V=R/g+O(1)\), error
less than one. It satisfies
\[
 V>2^{82292495},\qquad X_g/(ZV)<2^9,\qquad
                   \sum_g V/R<2 .
\]

For \(m\le2^{100}\) take each of the at most
\(2^{\omega(m)}\) simple roots modulo \(m^2\).
The root progression has more than \(2^{73000000}\)
terms even after rounding. The prime cofactor
sieve uses only split primes above \(B=2^{25}\).
They are prime to \(18Z\). At most four of these
divide \(m\), and discarding them costs at most
\(\exp(8/(B-1))\). The cofactor exceeds
\(2^{36000000}\). The [prime numerator bound](quadratic_line_triple_sum.md)
therefore still gives \(c=.00000124\).
In the square sum the smaller cutoff \(B_0=2^{20}\)
matters. Use the telescope
\(\sum_{q>B_0,\ q\text{ odd}}2/(q^2-1)=1/B_0\)
over integers. Subtract just \(g=m=1\) from the
Euler products, retaining \(g>1,m=1\). With
\(b=EB/(B-1)+1/(B_0-1)\), the full small-square
charge at \(W=2^{23}\) draws is bounded by
\[
 Wc(1+2^{-100})b/(1-b)<.000396260714 .
\]
For \(2^{100}<m<M_0=\lceil V/2^{300}\rceil\)
use \(2^{\omega(m)}\le m^{1/20}\), so the
main fraction is below \((20/19)2^{-95}\) by
integration. The endpoint divisor sum costs
less than \(2^{-272}\).

### Large reduced squares

Allow any positive cofactor \(r\). In a dyadic
box starting at \(M\ge M_0\), require
\[
 1\le r\le T=X_g^2/M^2,\qquad
 r=A_g^2m^{-2}\bmod D,\quad D=Z^2 .
\]
Each pair determines at most one positive \(t_g\).
For \(M<2^{9000000}V\) a prime-researcher pointed
out that the ratio bound permits a **single**
cofactor interval. \(T/D<2^{618}\) and
\(MT/D<2^{318}V\). Use \(Q\) the product of the
first 1,024 inert primes at least 11, of bit length
12,759. Only a fraction \((3/5)^{1024}<2^{-754}\)
of class pairs can pass the [local square conditions](quadratic_fold_sieve.md).
Including the endpoints of both progressions,
the zero term is at most
\(2^{-754}(M+Q)(T+Q)/D<2^{-435}V\) per box.
Summed over fewer than \(2^{28}\) boxes this
costs below \(2^{-407}V\).

At nonzero vertical frequency \(v\), on a horizontal
progression of step \(2Q\), use the
[translated correlation proof](quadratic_line_differences.md).
Set \(P=2^{32000000}L^2,\ H=2^{30000000}\),
so \(PH<M\) and the odd CRT weight is unchanged.
For \(1\le j<H\), \(d=v_2(2QjP)\) lies between
32,000,001 and 62,000,000. Except at multiples
of \(2^{80000000}\) the reduced dyadic exponent
\(e=2k-d-1-v_2(v)\) lies between 24,096,416 and
134,096,414. Thus the eight-root stationary bound
including the incomplete interval is at most
\(8\cdot2^{\lceil e/2\rceil+27}\le2^{67048237}\).
The Cauchy estimate now uses
\[
 |S_v|^2\le 2M(M/H+2^{67048237}),\qquad M<2^{91292752}.
\]
Hence \(|S_v|<2^{79170496}\). The exceptional
frequencies cost at most \(M2^{27-80000000}\)
by the geometric sum bound. Including the ordinary
vertical mass, \(Q^2\) classes and all boxes gives
less than \(2^{79196070}\). Even splitting into
the proposed \(2^{20}\) pieces would leave ample
margin on this error.

For later dyadic starts use only the congruence
modulo \(D'=(Z/2^{4000000})^2\) up to \(m<D'\).
The previous range ends before \(D'\), and both
interval lengths now fit within \(D'\). The
main term over all boxes relative to \(V\) is at most
\(2^{18+8000000-9000000+28}=2^{-999954}\).
Put \(Z'=\sqrt{D'}\), \(s_L=41003\). The complete
graph error over all boxes is at most
\(2Z'3^{s_L}\tau(Z')2^{55+28}<2^{79926778}\),
using \(\tau(Z')<2^{27+s_L}\). Finally, for
\(m\ge D'\) each \(r<(X_g/D')^2\) gives at most
\(4\cdot2^{s_L}\) roots with at most \(1+X_g/D'\)
lifts each, below \(2^{19508315}\) pairs in total.
The whole range \(m\ge M_0\) costs below \(2^{-400}V\).

After the sum over \(g\), both larger-square ranges
together cost less than \(4.46\cdot10^{-22}\) per
\(W\). The large-gcd contribution is below
\(6.47\cdot10^{-27}\). The combined probability
of **any** false mark is below **.0004** at \(W\)
and scales linearly as an upper bound for fewer
positions. Uniform marginals suffice.

## Conditional selection and price

Assume the prime fraction \(p\) obeys
\(.87\le Wp\le1.05\). The [local product](quadratic_line_proth_density.md)
gives .89969000–.89972514 for \(Wp\). This is
a model assumption with no empirical confidence level.
Take six independent binary affine maps, each with
one uniform \(I\)-bit intercept and independent uniform
directions. Use Gray prefixes at the following caps.
\[
                     2^{22},2^{21},2^{20},2^{19},2^{18},2^{18}.
\]
Test whole blocks until odd, assume the last if
necessary and bisect by parity. If any block is
odd and no composite is marked, at most 23 answers
recover a prime. Every bisection at full capacity
is itself a binary affine flat. Repeated positions
are allowed and charged, with probability of any
repeat at most \(\binom W2/R\).

For the [prime majorant](quadratic_line_walsh.md)
use only primes above \(2^{25}\) and \(w=800000\).
The majorant retains exactly the needed root counts
at these primes. The ideal-sum bound gives
\(\mu=1/G<.0000559\), and the [one-axis estimate](quadratic_line_rectangle.md)
gives relative Walsh error below \(2^{-850}\).
The present index is longer than that axis, so all
its transition-block lower bounds apply. Hence
the four-hit probability on a parallelogram is
at most \(\mu(p^3+2^{-850}p^2)<.000056p^3\).

For \(n\) slots set \(x=1.05n/W\), \(p_0=.87/W\).
Use the [sixth moment](quadratic_line_bch.md) and
[affine correction](quadratic_line_affine_moments.md).
A lower bound for an odd count of true primes is
\[
 a_n=\frac{1-B_6(n,p_0)}2
   -.000056\left(\frac{x^3}3+\frac2{45}(16x^5+15x^4)\right).
\]
The clean term increases in \(p\) through \(np=.525\).
The debit uses the upper endpoint, ignoring the
favorable fifth moment. Thus the net floor is
\(1-\prod_i(1-a_{n_i})-.0004\sum_i n_i/W\).
For six-wise sampling omit the debit inside \(a_n\).
The increment of the clean term is at least
\(.178p_0\), the debit increment below \(.001p_0\)
by differentiating on \(x\le.525\). Each other
miss factor exceeds or equals \((1-p_0)^{n_i}\),
so the gain exceeds the linear contamination cost.
This justifies the first crossing on balanced lengths.

| Draw | First crossing | Prior floor | Crossing floor | Full-capacity floor |
| --- | ---: | ---: | ---: | ---: |
| Six-wise | 7,576,396 | .49999997758 | .50000001187 | .52562175359 |
| Affine | 7,576,469 | .49999999540 | .50000002969 | .52561663607 |

Only the first block is shortened at either crossing.
A separate prime-researcher confirmed the six-wise
threshold by exact rational arithmetic. The full
affine plan leaves .0256166 total failure allowance
beyond the stated charges, about .0011137 per answer
if bounded along the exact path.

Each index occupies 10,286,594 bytes. All intercepts
and directions take 1,275,537,656 bytes, or 257,164,850
bytes for the largest current seed plus two buffers.
Store seeds for the active block and discard on a miss.
Every path visits at most \(W\) positions including
bisections and one reconstruction. Charging two reads
and a write per Gray step, seed writes and 24 restarts
at up to 22 directions gives 258,888,677,422,520 bytes.
At 1 ms per slot that needs 30.862 decimal GB/s.

Reserve 75 days for setup, generation overhead, retries
and verification overhead, plus 1 ms per slot. Pay
for the proof and a complete independent replay at
\(4k-1\) squares of 6.6899224 ms and at most \(2k\)
doublings each. The [three T4 scenarios](quadratic_line_proth_density.md)
give 25.722, 27.644 and 38.582 days per path.
All acquisition including setup and recovery must fit
within the remaining **238.460, 234.615 or 212.738 days**,
equivalently 10.368, 10.201 or 9.249 days per query
on average. These are unverified price targets. Even
reading one bit per cell of the initial \(2X\) box
at 320 decimal GB/s takes over \(2^{166096351}\)
years. The exact fold supplies no affordable acquisition
algorithm yet. Direct testing of this line requires a
modeled 455,418–683,154 T4-years at half odds.

## Replay

Run [the program](quadratic_line_proth_fold.py) with the
[one-core command](quadratic_line_supply.md). The five
boxes used 21,824 lifted cells and 69,888 literal
cross-checks. The mod-nine projection kept 1,631.
All eleven labels agreed with positive enumeration
and independent ideal allocation. Dropping nine,
taking a single canonical lift and completing both
square sums early gave five, four and four incorrect
bits. The affine replay with all nonempty masks made
71,592 queries, including 2,396 odd answers, 285,152
address occurrences and 338 maps with repeats.

The 243 endpoint checks included 36 primes, three
imprimitive inputs and one marked composite. Both
deterministic tests agreed with factorization, and
all prime roots had the predicted nonsquare sign.
The four singular controls gave two false ordinary
marks with reduced square part one and three cases
of a prime dividing the gcd. The final M4 run took
.55 CPU seconds, .57 wall seconds and 62,242,816
bytes peak RSS. The first used .49 CPU seconds.
No target powers or predictive holdouts were needed.
