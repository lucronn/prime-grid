# Can binary recurrences sum a quadratic sign?

## Protocol · 2026-12-16

Use the [four-sign test](quadratic.md) on either wide binary
interval. Its summand has the form \(F(x^2/N)\) where \(F\)
is binary, periodic of period one, and constant between consecutive
multiples of \(1/q\). Include the individual sign
\(\lfloor2cx^2/N\rfloor\bmod2\), the joint four-bit expression,
and positive integer arguments up to 129 bits. Test whether
the quadratic phase can be nearly linear on a chosen subcube
of the index bits. A comparison between two separated index
blocks would witness a large binary rank. Seek a rank above
\(2^{128}\) for every ordering of the bits, including after
first summing all assignments to at least a million low bits.
This test concerns exact linear representations of the
summand or block sums. Do not infer a lower bound on a single
fixed total parity from it.

* Use exact small controls at both signs, all odd \(m\)-bit
  multipliers for \(5\le m\le8\), and \(a,b\) from
  \((3,5),(5,3),(3,-1),(7,2)\). Compute the binary rank
  across the natural low/high split for \(x<2^{2m-2}\).
  Retain whole inputs, zeros, nonunits and constants as
  arithmetic checks. For a small group of index bits exhaust
  every balanced partition in the pairing argument. Check
  the embedded comparison and equality matrices directly on
  longer symbolic test sizes, with no full period generated.
* Look separately for a cancellation unique to the total sum.
  On the minus interval, \(D=2^m,\ N=Dk-1\) implies a complete
  grid of \(k D\) positions including the repeated zero. Study
  the permutation \(x=i+kj\mapsto Di+j\bmod N\), and try
  imposing a short rotation on the quadratic signs. Test
  whether it gives a cheaper character evaluation. Require a
  proof or a counterexample and include the cost of discovering
  and using any short cycles.
* Use [the 12-bit scenario](quadratic.md) as the reference
  with the same candidate supply, TF26 history and independent
  proof replay. Give no credit for a rank calculation alone.
  Preserve both earlier confirmation blocks.

### Extension before controls

For the grid rotation try a stronger statement. Fix up to
\(2^{17}\) distinct times below \(2^{40}\), and at each one
prescribe any open interval of length at least \(2^{-25}\)
for the fractional part of \(D^{2r}x^2/N\). On a typical
input can all patterns occur? Test the estimate using a
high power of a Fejér kernel as a minorant and the
[large-prime supply bound](primitive.md). Check every pair
of distinct times below six against the four sign patterns
on the small minus inputs, and identify which products
have a large common factor with \(N\). For roots at the
half-interval grid points check the boundaries separately.
Use exact small Fourier coefficients and direct sign counts.
The primary target is a proof of existence for every pattern
in this range outside a fraction below \(2^{-64}\) of raw
inputs. Charge the cost of constructing a short cycle or
exceptional modulus explicitly if either is needed.

### Quantitative sampling refinement

Seek relative, uniform estimates for the joint cell probabilities
at up to **330,000** adaptively selected distinct rotation times
per random start. Give the observer the entire partition cut by
all fractions of denominator at most \(2^{25}\), including
every individual sign and four-sign query with 12-bit arguments.
Allow either uniform residues or uniform units as hidden
starts. Compare these observations with independent continuous
phases at distinct times, remembering repeated observations.
Require relative error below \(2^{-400}\) even on the shortest
cells, outside a fraction below \(2^{-128}\) of raw inputs.
Budget up to \(2^{40}\) independent starts on each of
\(2^{40}\) uniform TF26 proposals. Price twelve complete
tests and one independent replay. Separately test whether a
pointwise sum of differences of grid functions at affine
transforms of \(x\), plus individual signs, could recover
the four-bit summand after summing over all \(x\).

## A comparison embedded in every bit order

Fix \(m=166096404\), \(D=2^m\), \(N=Dk\pm1\), and odd
\(D/2<k<D\). Take any periodic binary \(F\) with different
values on two open cells of the grid of spacing \(1/q\).
The function may be arbitrary at the endpoints. On the
complete range \(0\le x<2^{2m-2}\) consider
\[
 F(x^2/N),\quad\text{or}\quad
 \sum_{u=0}^{2^h-1}F((2^h y+u)^2/N)\bmod2
\]
as a function of the bits above the \(h\) summed ones.
This range is contained in the half-list after adjoining
zero. The full unsummed half-list with zero padding also
contains the submatrices below.

For \(q\le2^{25}\), any exact binary linear tree contraction
has a cut of rank at least **\(2^{8304816}\)** before summing,
and at least **\(2^{54816}\)** even after summing out the
lowest **55 million bits**. The same holds in any sequential
variable order. The four-sign function with positive
\(a\ge2,\ |b|\ge2\) uses \(q=2|ab|\). To see that it
changes, take an open cell with \(L_{ab}=0\) in each of the
intervals \((0,1/(2|b|)),(1/(2|b|),1/|b|)\). They each
contain \(a\) fine cells, with alternating \(L_{ab}\). On
the chosen cells \(L_1=0\) and \(L_b\) differs. For \(b=-1\)
the expression reduces to \(L_a+L_1\) off the boundaries,
also nonconstant. Here \(L_c=\lfloor2ct\rfloor\bmod2\) at
phase \(t\). A constant kernel, for example \(a=1\), is
outside the claim.

**Choice of sites.** Put
\[
 \ell=\lceil\log_2(8q)\rceil,\quad
 n=\lfloor(m-3h-3\ell-12)/5\rfloor,\quad W=h+n,\quad
 r=W+\ell,\quad s=W+n+\ell+2 .
\]
One can increase \(\ell\) in these formulas. Require \(n\ge1\).
Use the two groups of \(n\) bit positions starting at \(h\)
and \(s+h\). A binary tree or variable order has a cut with
at least a third of these \(2n\) positions on each side by
the [balanced-edge argument](subset.md). Suppose \(u,v\)
of the two groups are on the first side. The number of
separated cross-group pairs is \(n(u+v)-2uv\ge4n^2/9\).
At a displacement \(k=s+d\) at most \(n-|d|\) pairs exist.
If no displacement separates more than \(t\) pairs, the
total is at most \(2nt-t^2\) by summing
\(\min(t,n-|d|)\). Choose a displacement with
\(t\ge(1-\sqrt5/3)n>n/4\) separated pairs. Here \(k\)
denotes this displacement only in the embedding.

**Choosing the phase.** Put
\[
 \alpha=2^{-r}(1-2^{-k}),\qquad C=N\alpha/2,\qquad
 H=2^{\max(s+W,k+r)} .
\]
We have \(k\ge r+3\) and \(H2^r\le2^{m-11}\).
Choose an upward jump of \(F\) at \(\theta\) and set
\(\beta=\theta+2^{-r-1}\) if \(h=0\), otherwise
\(\beta=\theta-2^{-r-1}\). Take
\[
 x_* = C+\sqrt{N(1+\{\beta+N\alpha^2/4\})},\qquad
 x_0=H\lfloor x_*/H\rfloor .
\]
Vary \(x=x_0+v,\ v=2^h(X+2^k Y)+u\) with \(0\le u<2^h\).
Use bits of \(X,Y<2^n\) only at the selected positions,
so \(0\le v<2^{s+W}\le H\). The base has all these
positions zero. The size bounds give \(0<x<2^{2m-2}\).

Complete the square as
\[
 x^2/N=\alpha x-N\alpha^2/4+(x-C)^2/N .
\]
The linear part at the base is integral. The last term
differs from its value at \(x_*\) by at most \(4H/\sqrt N\).
Modulo one, the remaining linear part is
\[
 2^{-r}(2^h(X-Y)+u)-2^{-r-k}(2^h X+u).
\]
The last correction has magnitude at most \(2^{-r}2^{W-k}\).
The two errors together are below \(2^{-r}/8\), and
the entire displacement from the jump is below \(1/q\).
Thus the value is exactly \(1_{X\ge Y}\) for \(h=0\).
For \(h>0\) the crossing occurs when \(2^h(X-Y)+u\ge1\).
Summing out \(u\) cancels all cases except \(X=Y\).

When the two bits of a pair face the opposite way across the
cut, complement both to maintain the left-minus-right order
after exchanging their roles. The resulting submatrix is
unit triangular or the identity on \(2^t\) indices. This
proves the rank. It also gives that many different rows for
an explicit ordered decision diagram. It leaves a direct
algorithm for just the total parity open. For larger grids
\(q\le2^{259},2^{951}\) the corresponding exponents after
summing 55 million low bits are at least 54,781 and 54,677.

## Which signs could cancel by reciprocity?

For \(a\le b\) among 2 and the first 512 odd primes, consider
the **131,841** four-sign functions \(F_{a,b}(x^2/N)\).
They are linearly independent over the binary field modulo
the following pointwise expressions on a target input.

* Constants and individual signs \(\lfloor2c x^2/N\rfloor\bmod2\).
* Sums of terms
  \(G_i((A_i x+B_i)^2/N)+G_i((C_i x+E_i)^2/N)\), with the
  same binary step function in the two terms, both slopes
  nonzero and all coefficients integral.

Allow arbitrary finite sums. Each coefficient magnitude and
each grid denominator for the individual signs and step
functions may be as large as \(U=2^{20762049}\). The functions
and coefficients may depend on \(N\). Both slopes must be
nonzero so that a term cannot simply leave one arbitrary
function unpaired.

**Proof.** Suppose the identity holds at every integer in
the half-list. Replace \(x^2/N\) by a real \(t\) and the
transformed phases by \(A_i^2t,C_i^2t\). All breaks now
have denominators at most \(U^3\), so distinct breaks are
at least \(U^{-6}\) apart. At the midpoint of each open cell
take \(x=\lfloor\sqrt{tN}\rfloor\). The phase errors are
at most \(6U^2/\sqrt N<U^{-6}/2\). Before transformation,
distance to a pulled-back break is at least \(U^{-6}/2\).
After multiplying by the squared slope it can only increase
for the corresponding break. Hence the real identity holds
off every break.

First sum at \(t=j^2/l\) for units \(j\) modulo simultaneous
sign, taking successively \(l=p,p^2\) with an auxiliary
prime \(p>U^3,\ p=3\bmod4\). All arguments avoid the
breaks. Every squared slope permutes these arguments.
The paired terms cancel and the constants have equal parity.
Each joint term has the same sum at the two moduli by the
quadratic formula, since \(\lceil1/2\rceil=\lceil2/2\rceil\)
and multiples of \(p\) at \(p^2\) contribute zero. Every
nonzero individual sign changes by one. Indeed each twisted
square \(r\) modulo \(p\) has all \(p\) lifts, of which
\((p-1)/2+1_{r>p/2}\) lie above the half cutoff. The
change is \((p-1)^2/4=1\bmod2\). Thus an even number of
nonzero individual signs must occur.

Now sum at an auxiliary prime \(l>U^3,\ l=1\bmod4\).
Each nonzero individual sign sums to \((l-1)/4\) since
the residues are closed under negation. Their even count
annuls the total. Constants also cancel. Each joint term
contributes \(x_l(a)x_l(b)\). CRT, quadratic reciprocity and
Dirichlet's theorem allow every assignment of the 513 bits
at such primes, using \(l\bmod8\) for the bit at two.
The monomials are independent as binary functions, counting
the diagonal as degree one. This proves the assertion.
The \(b=-1\) reduction to two single signs is a genuine
cancellation outside the asserted list.

## Sampling along the grid permutation

For the minus sign the \(k\)-by-\(D\) grid has \(N+1\)
positions. With \(0\le i<k,\ 0\le j<D\),
\[
 x=i+kj\longmapsto Di+j\equiv Dx\bmod N .
\]
The two representations of zero are at the endpoints. On
the sign quotient multiplication by \(D\) is a permutation.
Write \(t_r=\{D^{2r}x^2/N\}\), \(0\le r<2^{40}\). The
following phase estimates also apply to the plus sign.

* Except on a raw fraction below \(2^{-599925}\), for any
  600,000 distinct times and any open intervals of length
  at least \(2^{-25}\), there is a **unit** \(x\) realizing
  that pattern. Smaller lists are included.
* Give an observer the half-open cell of \(t_r\) between
  neighboring fractions with denominator at most \(2^{25}\).
  Except on a raw fraction below \(2^{-2279477}\), at
  **330,000** distinct times the probability of each joint
  cell agrees to relative error below \(2^{-440}\) with
  independent continuous uniform phases. The initial \(x\)
  can be uniform over all residues or over the units.
  These are bounds for each qualifying \(N\), with the
  possible exceptions for the two results counted separately.

### How large can a common divisor be?

Fix a nonzero Fourier vector on \(s\le600000\) distinct
times with \(|h_j|\le2^m\) and put
\[
 c=\sum_j h_j D^{2r_j}.
\]
The lowest occupied digit shows \(c\ne0\) since \(D<D^2\),
and \(\log_2|c|<2^{70}\). Put \(K=2^{m-2}\) as before,
\(B=2^{30000000}\). On a uniform raw proposal,
\[
 \Pr(\gcd(N,c)>K)<2^{-29999928}.
\]
If the gcd has a prime divisor above \(B\), union over
the at most \(2^{70}\) prime divisors of \(c\), at cost
\(2^{70}(1/B+1/K)\). Otherwise a divisor \(d\) of both
numbers lies in \((K/B,K]\) by multiplying successive prime
factors. Charge \(2/d\) for each odd \(d\) and bound by
\[
 2(B/K)^{1/4}\sum_{d\mid |c|} d^{-3/4}
 \le 2(B/K)^{1/4}
     \prod_{j=2}^{2^{70}+1}(1-j^{-3/4})^{-1}.
\]
The base-two log of the product is below 2,200,000 by
\(-\log(1-z)\le2z\) for \(z\le2^{-3/4}\) and integration.
This proves the estimate for a **fixed** vector. A direct
union over all vectors is unnecessary.

### Quadratic means

When the gcd is at most \(K\), the conductor
\(d=N/\gcd(N,c)>2^{m+1}\). For uniform residues the
quadratic mean of \(\exp(2\pi i c x^2/N)\) has magnitude
\(1/\sqrt d\) by the complete Gauss sum. For uniform
units, CRT splits the mean into prime-power means of unit
frequencies. At \(p^e\) for \(e\ge2\) summing over lifts
by \(p^{e-1}\) gives zero from the nonzero linear term.
At \(p\) the Gauss sum with the zero term omitted gives
at most \(1/(\sqrt p-1)\). For \(p\ge5\),
\(\sqrt p-1>(11/20)\sqrt p>p^{1/8}\). Give three the
trivial bound. Thus in both sampling models every such
nonconstant mean has magnitude below \(2^{-20762000}\).

### Uniform estimates for all intervals and times

Let \(A(h)\) be an absolute Fourier coefficient envelope
for every test function in one coordinate. Write
\(\sum_h A(h)\le2^b\), with tail beyond \(2^m\) at
most \(2^{e-m}\). For a fixed time set sum the product
envelopes of nonzero vectors in the cutoff with
\(\gcd(N,c)>K\). Its expectation is below
\(2^{bs-29999928}\). Markov at \(2^{-Z}\) and a union
over time sets give an exceptional raw fraction below
\[
 {2^{40}\choose s}\,2^{bs+Z-29999928}.
\]
Off this set the difference between the mean of a product
and the product of the continuous means is bounded by
\[
 2^{-Z}+2^{bs-20762000}+s\,2^{e-m+b(s-1)} .
\]
The last term accounts for any frequency outside the cutoff.
The same bound works for all choices of the functions under
the envelope. This avoids a union over all phase locations.

For **existence** use a triangle of height one, halfwidth
\(w=2^{-26}\), inside each interval. Its Fourier magnitudes
are \(w(\sin(\pi h w)/(\pi h w))^2\), including \(w\)
at zero. They sum to one by evaluation at the peak, and the
tail is at most \(2^{27-m}\). Take \(s=600000,\ b=0,\
e=27,\ Z=26s+2\). The error is less than \(w^s\), so some
unit realizes all positive values. Using
\({2^{40}\choose s}\le(3\cdot2^{40}/s)^s<2^{23s}\)
gives exceptional fraction below \(2^{-599926}\).

For **relative probabilities**, each cell has length
\(l\ge2^{-50}\) by separation of reduced fractions. Expand
and shrink it by \(\delta=2^{-512}\) at each end and convolve
both versions with the uniform measure on \([-\delta,\delta]\).
The two functions bound the half-open indicator pointwise,
including the boundary, with means \(l\pm2\delta\).
An envelope at \(h\ne0\) is
\(\min(1/|h|,1/(\delta h^2))\), with one at zero.
Summation gives \(b=10,\ e=513\). Take \(s=330000\),
\(Z=50s+450\) and use the binomial bound \(2^{24s}\).
This gives exception probability below \(2^{-2279478}\).
Dividing the error bound by the smallest product volume
\(2^{-50s}\) and including the relative smoothing cost
\((1+2^{-461})^s-1<2^{-441}\) gives the claimed precision.
Summing cells proves the estimate also for shorter lists.
On TF26 inputs the only possible rational grid boundary is
zero. Its probability on raw residues is
\(\prod_{p^e\parallel N}p^{-\lceil e/2\rceil}\le N^{-1/2}\),
and it never occurs on units. Charge this separately if the
sign convention at zero differs from the neighboring cell.

### Independent finite minorant

The initial \(s=2^{17}\) existence target also has a direct
proof. Set \(B_0=2^{26}\) and form
\[
 P(t)=\left|B_0^{-1}\sum_{j=0}^{B_0-1}
                   e^{2\pi i j t}\right|^{64}.
\]
It has degree below \(2^{31}\), absolute coefficient sum
one and mean \(\mu>2^{-31}\). The mean is the collision
probability of two independent sums of 32 uniform digits,
each with support smaller than \(2^{31}\). Outside distance
\(1/B_0\) it is at most \(2^{-64}\) by the geometric sum.
Center copies \(P_i\) in the desired intervals. The product
minus \(2^{-64}\) times the sum of products omitting each
coordinate in turn is a minorant, with integral at least
\((1-2^{-16})\mu^s\) and absolute Fourier sum below two.

Form the product of the nonzero integers \(c\) above for
all possible time sets and modes of this minorant.
The base-two log of its logarithmic bit budget is below
\((40+32-11.25)s+70=7962694\), using the last three
quarters of \(s!\) in the denominator of the binomial bound.
By [the smooth-factor estimate](primitive.md) one prime
divisor of \(N\) exceeds \(2^{8200000}\) except on a raw
fraction below \(2^{-65}\). The probability that any prime
this large also divides the product is at most
\(2^{7962694}(2^{-8200000}+1/K)\).
Else each nonzero full-residue quadratic mean is below
\(2^{-4100000}\). Since \(31s=4063232\), the minorant
has positive expectation. This earlier estimate need only
produce a residue. The weighted argument above covers units.

## Consequences for the search

**Cancellation.** Suppose \(F(t_0)=c+G(x)+G(Dx)\) pointwise
in the binary field and \(G\) sees only labels of a fixed
grid with \(q\le2^{25}\) on the orbit. Feed the procedure
the same cell every time, choosing one where \(F\ne c\).
If the two adaptive executions together with time zero
involve at most 600,000 distinct times in the allowed range,
some actual unit realizes this transcript. The two outputs
coincide, a contradiction. This covers nonlinear functions of
the labels as well as linear recurrences. A cycle common to
the entire unit sign quotient of length below \(2^{40}\)
would already contradict the two-time result. Testing a
proposed short return by \(\gcd(N,D^{2r}-1)\) can still give
a factor on special inputs. A direct search for all returns
up to the limit would need up to \(2^{40}\) modular stages
per input and supplies no common return on the covered ones.

**Ranking by sampled signs.** Let a score see only the phase
cells for independent hidden starts, including any trained
function of those data. The observation times can depend on
earlier cells, with repetitions remembered. A transcript
fixes one rectangle on the distinct times, so the relative
estimate holds even for adaptive decisions. For up to
\(2^{40}\) starts on each of \(2^{40}\) independent uniform
TF26 proposals, the likelihood ratio to independent phases
is within \(2^{-358}\) of one on covered inputs. Union over
the exceptions and exact zero boundaries adds less than
\(2^{-256}\). In the comparison model the labels give
no ranking information. The [raw prime cap](probe.md)
divided by TF26 survival above 0.057 and multiplied by
twelve therefore gives a true-prime success bound below
**0.000732%** even granting all sampling and scoring for
free. The observation model hides the numeric starting
residue and other candidate data, and assumes independent
proposals.

The usual one-T4 scenario at 26.11 days per completion fits
twelve attempts and one replay in a year before overhead.
These results give no credit towards the [12-bit evaluator](quadratic.md),
which still needs a total-parity algorithm within 0.1371
seconds per pair under the design assumptions. The ordinary
TF26 model remains 4,972,340 full tests plus a replay,
about 355,449 T4-years before other costs.

## Finite checks

Run [python3 -B sign_rank.py](sign_rank.py). Across 1,200
natural-cut matrices of dimensions 16, 32, 64 and 128, the
minimum ranks were 13, 29, 61 and 125 respectively. All
17,852 balanced partitions satisfied the pairing bound and
all 196,800 directly evaluated phase bits gave the predicted
128 embedded ranks. The affine check had rank 15 on the
15 pair columns for five primes, using 94 auxiliary prime
rows and 150 further prime-square comparisons.

All 3,594,240 grid transpositions agreed. Of 1,800 time
pairs, 940 gave a proper gcd and just one pair missed a
binary pattern. At \(m=6,\ k=59,\ N=3775\) the fifth power
of \(D^2\) is one modulo \(N\). The two signs at times zero
and five coincide identically. Exact coefficient checks
covered 30 kernel powers and 8,064 raw and unit quadratic
mean squares. Independent review confirmed the embedding,
sharpened the time bound and checked the relative error and
the affine extension to two. The Apple M4 run with Python
3.14.6 and NumPy 2.5.1 took 0.87 seconds wall, 0.85 seconds
CPU and under 45.1 MiB peak RSS. No GPU or target test.
