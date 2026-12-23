# Locating two prime positions with three fractional sums

Three 320-bit fractions suffice to recover up to two prime positions on a
fresh grid of 5,490,000 numbers. Given the fractions to the specified
accuracy and the final order checks, the probability of discovering and
certifying a 100-million-digit prime exceeds **50.0034199%**. This is a
conditional search algorithm. The dense calculation of the fractions
is still infeasible.

The decoder recovered all 219 prime occurrences on 203 reduced batches
with at most two distinct primes, for each of two independently sized
multipliers. On the same inputs with part of the multiplier removed,
every tested case with a prime and two or more uncanceled composites
missed all the primes. The size bounds below explain why the dense
version has little scope for improvement. [Offline replay](grid_flat_locator.py)

## Setup and result

Use the [flat grid and shared sampler](grid_reciprocal_flat.md). Put
\(N=332192810\), \(H=2^{N+44}\), \(T=5000\). The fresh step q is a
product of 216,697 proven 512-bit primes, sampled with the specified
abort rule. Take the smallest primorial W with \(R=qW\ge2^N\).
Write \(y\) for its largest prime, \(D=W/\varphi(W)\), and put
\[
 M=TW,\quad J=(T+1)W,\quad A=qJ.
\]
Here \(33.56713977<D<33.57485475,\ 2^{221243946}<W<2^{221460671}\),
\(J<R,\ A<H\). All admissible labels are
\[
 n=1+qh,\quad W\le h<J,\quad \gcd(n,W)=1.
\]
There are \(M/D\) of them. A row uses \(h=c+Wd,\ 1\le d\le T\) with
a common \(0\le c<W\).

The algorithm uses a positive integer C divisible by every admissible
composite and coprime to every admissible prime. One construction uses
only the step and the wheel. Its bit length is between
\(3294000M\) and \(3305500M+1\) for a good step. This replaces the
scale of a full factorial with the much smaller scale of the progression.
Even the lower bound is above \(2^{221243979}\) bits.

Allowing the multipliers to depend on **all sampled labels** gives a
different bound. For the three sums and acceptance rule below, any list
of positive multipliers with total dense length below
**1,823,723,873,994,292 bits** (227.96548 decimal TB) succeeds with
probability below \(1.36\cdot10^{-10}\). Reused integers count once.
These are lengths of explicit integers. The limits leave open implicit
formulas, computing the fractions directly and other discovery methods.

## Constructing one common multiplier

For \(0\le b\le128\), put \(B=\lfloor J/2^b\rfloor\),
\(V=\lfloor\sqrt A\rfloor\), and write \(\mathcal L(x)\) for
\(\operatorname{lcm}(1,\ldots,x)\). We have \(V<B\) and \(2^b q<R\).
Mark each admissible h for which \(1+qh\) is divisible by a prime
below \(2^b q\). This uses one residue of h per prime coprime to q.
Use
\[
 C=\operatorname{lcm}\left(\mathcal L(B)\mathcal L(V)^2,\ 
                   \{1+qh:h\text{ marked}\}\right).
\]
Every marked label is composite. If an unmarked composite has a prime
factor above B, its other factor is smaller than \(2^b q\), a
contradiction. For any \(p^e\mid n\) with \(p\le B\), the first lcm
covers p and the second covers \(p^{\lfloor e/2\rfloor}\).
Thus every composite divides C. A prime label exceeds R and cannot
divide another label since it would divide the difference in h, of
magnitude less than M. It divides neither small lcm.

If \(C_*\) is the least common multiple of just the admissible
composites, then \(C_*\mid C\mid C_*\mathcal L(B)\mathcal L(V)^2\).
At \(b=128\) the excess in log length is below \(2^{-147}\log_2 C_*\)
by the size calculation below. The prime screen and construction are
already too large for direct implementation.

## Three readings and the location algorithm

Draw 1,098 admissible rows using the shared 64-bit prime v, uniform
z modulo W and up to 50,000 independent tickets \(0\le t<v\).
The shift is \(c=(z+t)v^{-1}\bmod W\). A shortfall counts as failure.
Rank cells from one, row by row. Ignore later occurrences of the
same label, preserving all original ranks. For the general version,
assign a positive multiplier \(C_i\) to each retained rank, fixed before
the following random draws. In the construction all \(C_i=C\).

Choose U uniformly from \([0,H)\), and independently give each position
a uniform integer \(1\le w_i\le2^{128}\). With \(Q=2^{320}\), let the
three readings \(m_j\in[0,Q)\) be integers satisfying
\[
 \left\|m_j/Q-U\sum_i w_i C_i i^j/n_i\right\|\le 1/Q,
 \qquad j=0,1,2 ,
\]
where the norm denotes distance to the nearest integer. Only prime
terms survive modulo one for the constructed C. A direct implementation
can sum fixed-point approximations with 24 guard bits and then round.
The total truncation error before rounding is below half a unit.

Put \(L=2^{23}\). If all three readings have distance at most one
from zero modulo Q, return no candidates. Otherwise use an LLL-reduced
basis of the four-dimensional integer lattice with rows
\[
 \begin{pmatrix}
 1&0&0&m_0\\
 0&L&0&m_1\\
 0&0&L^2&m_2\\
 0&0&0&Q
 \end{pmatrix}.
\]
Require the squared lengths of successive orthogonalized basis vectors
to be at least half the preceding ones. The replay checks this by
exact Gram determinants and verifies the unimodular basis change.
The first vector has length at most \(\sqrt8\) times the shortest
nonzero length. Indeed the last nonzero coordinate in a basis expansion
gives a component of length at least that orthogonalized length.

Reject if the first vector is longer than \(16L^2\). For a returned
vector \((a,Lb,L^2c,r)\) test only the in-range integer roots of
\(P(x)=a+bx+cx^2\), by the original order and discriminant certificate.
A nonzero vector this short has nonzero P. The construction imposes
\(r\equiv a m_0+b m_1+c m_2\bmod Q\).

At two prime ranks i,k the polynomial \((x-i)(x-k)\) gives a vector
of squared length at most \(22L^4\), including the rounding contribution
\((1+i+k+ik)^2\le16L^4\). Hence the returned vector passes the norm test.
At a single prime i the polynomial \(x-i\) gives length at most \(2L\).
The first vector then has length below \(6L<L^2\), forcing a linear
or constant polynomial.

### Why unrelated short relations are rare

Call a position exposed if
\(n_i/\gcd(n_i,C_i)>2^{500}\). For the constructed C these are exactly
the prime positions. For any allowed multipliers, except with probability
below \(2^{-41}\), **every** short vector's polynomial vanishes at every
exposed position.

Indeed \(|a|\le2^{50}, |b|\le2^{27}, |c|\le16\), so there are fewer
than \(2^{86}\) possible polynomials. Each has \(|P(i)|<2^{52}\).
The relation implies
\[
 \left\|U\sum_i w_i C_i P(i)/n_i\right\|\le \delta=2^{52}/Q
\]
by the residual and rounding bounds. The early all-zero branch also
implies this inequality for \(P=1\).

For a fixed P violating the claimed vanishing, fix an exposed i with
\(P(i)\ne0\), before drawing U. If two choices of \(w_i\) work with
everything else fixed, their difference in absolute value satisfies
\(1\le d<2^{128}\) and \(\|U d C_i P(i)/n_i\|\le2\delta\).
The reduced denominator s is above \(2^{320}\) since
\(d|P(i)|<2^{180}\), and \(s\le n_i<H\). A uniform U hits each residue
modulo s with probability at most \(2/s\). Therefore for each d the
probability of this event is at most \(2(4\delta+2^{-320})\).
Outside the union over d, at most one weight works. The resulting
per-polynomial probability is at most
\[
 2^{-128}+2^{128}\cdot2(4\delta+2^{-320})<2^{-127}.
\]
Take the union over the bounded polynomials. This also handles
arbitrary errors inside the permitted reading intervals.

Consequently a sole hit is the unique linear root, and two hits
give the two distinct roots of a quadratic. The original probability
of one or two prime positions with passing witnesses exceeds
0.5000341992. Duplicated labels can only reduce this number of
distinct hits to one. Charge the same uniform witness failure budget
for the first occurrence and subtract the additional location loss.
The bound exceeds 0.500034199. [Sampling proof](grid_reciprocal_flat.md#event-probabilities-and-the-shared-sampler)

## Cost after observing the sampled numbers

Suppose \(C_i\) may depend on the full drawn grid and on each other,
with every distinct rank retained. Write \(C'\) for their least common
multiple. Three or more exposed positions give no prime nomination
outside the exceptional short-relation event. Otherwise
\[
 \operatorname{lcm}_i(n_i)\mid
 C'\prod_i\frac{n_i}{\gcd(n_i,C_i)},\qquad
 \log_2 C'\ge \log_2\operatorname{lcm}_i(n_i)-500\cdot5490000-2(N+44).
\]
The prior overlap estimate gives at least \(N-2048\) bits of log
length per distinct label except with probability below \(2^{-100}\).
The chance of any duplicate ticket is at most \(50000\cdot49999/2^{64}\).
This proves the dense length bound above after charging both exceptions
and the short-relation loss. A list's total bit length exceeds the
logarithm of its lcm. If earlier screening explicitly drops labels,
this argument charges only the retained subset.
[Overlap bound and reduced verification](grid_sphere_sanity.md#could-the-least-common-multiple-shrink-a-shared-calculation)

## Size across all admissible rows

Here the same C must work across the progression before we know the
sample. Let \(\psi(x)=\log\mathcal L(\lfloor x\rfloor)\).
At the large arguments here \(\psi(x)\le2x\) by the explicit theta
bound and the higher-power correction \(\sqrt x\log x\). For integral
x, expanding \(\log(x!)\) shows
\[
 \log x-1\le F(x)=\sum_{p^e\le x}\frac{\log p}{p^e}\le\log x+2 .
\]
For the lower bound use the integral for \(\log(x!)\). For the upper
bound the flooring loss is at most \(\psi(x)\).
[Theta estimate](https://arxiv.org/pdf/1002.0442#page=5)

Take \(K=\lfloor M/2^{4000}\rfloor\). For \(p\nmid qW,\ p^e\le K\)
the number of admissible labels divisible by \(p^e\) lies within
relative error \(2^{-400}\) of \(M/(D p^e)\). Apply Bonferroni at orders
127 and 128 to the wheel exclusions on that class. The ideal gap is
at most \(4^{128}/128!\) since \(\sum_{p\le y}1/p<\log D<4\).
All products involved are below \(2^{28\cdot128}\), one class per
product with at most one endpoint error. Both errors fit the margin.

The sum of the base-two logs contributed by primes \(p\le J\) in the
product of admissible labels is at most
\[
 (M/D)\log_2 M + 4018M-2M .
\]
For powers through K use the count above and \(F(K)\). For
\(K<p^e\le J\) use \(M/p^e+1\), costing at most
\((M\log(J/K)+3M+2J)/\log2\). For \(p\le J,\ p^e>J\), each power
occurs in at most one label, and \(p\le\sqrt A\). Their total is at
most \(\sqrt A\log_2 A<M\). The replay rounds these terms upward.

The labels have total log length at least \((M/D)\log_2 R\).
On a good q the progression estimate bounds the prime labels' total
by \(2M\) bits, on summing the log-weighted counts at the T columns.
Every remaining prime above J occurs just once, since \(J^2>A\)
and two labels have h difference smaller than J. Write G for the
product of these distinct large primes in composites. Then
\[
 \log_2 G\ge M\left((110732167-\log_2 T)/33.57485475-4018\right)
 >3294000M.
\]
Every universal C contains G. Conversely the small powers through
K contribute at least \((M/D)(\log_2 M-5040)\) bits. In the lower
Bonferroni bound discard all primes through \(2^{512}\), losing
at most \(2F(2^{512})\) in natural logs before the factor \(M/D\).
This covers every divisor of qW. Subtract from \((M/D)\log_2 A\)
to bound \(\log_2 G\) above. In the lcm of composites, small primes
through J contribute at most \((2J+\sqrt A\log A)/\log2\) bits.
For \(b=128\) the two auxiliary lcms add at most
\((2B+4\sqrt A)/\log2\), yielding the stated construction upper bound.

### Even partial coverage before sampling

Fix any positive C after q and before v,z and the tickets. If
\(\log_2 C\le3275000M\), at least 0.19% of admissible rows contain
an exposed composite with a prime factor above J missing from C.
Otherwise the log loss from G would be at most
\(0.0019(N+44)M/D\), contradicting the lower bound.

For the shared sampler let \(a=1/D\) and let \(\beta\ge0.0019\)
be that bad fraction. The raw indicators for acceptance and for
acceptance in a bad row have means a and \(a\beta\).
By the [spectrum estimate](grid_reciprocal_star_bounds.md#averaging-over-the-common-choices)
their conditional means given v,z stay within 10% relative error
except with probability at most
\(100\cdot5.937\cdot10^{-11}D(1+1/\beta)\).
Otherwise each accepted row has conditional bad probability at
least \(9\beta/11\). Extend the independent tickets beyond the cap
when upper bounding success. The probability of at most one bad row
in 1,098 acceptances is below 0.49094. Two distinct such rows use
both possible polynomial roots on composites. Adding the cap-free
duplicate bound for the original 50,000 proposals, step failure,
spectral error and short-relation exception gives success below 49.2%.

### Computing the multiplier implicitly at each label

Consider one rational formula in h, chosen after q and before sampling
the rows. Evaluate it at each \(n=1+qh\), with arithmetic allowed
modulo n throughout. Its constants have at most \(N+100\) bits.
Use binary addition, subtraction, multiplication and division by
units. The computation requires depth at least **221,243,952** to
give the locator a 50% chance of discovery in this model.

At a prime \(p\mid n\) evaluation agrees with replacing h by
\(-1/q\) and then reducing modulo p. Carry unreduced numerator and
denominator through the formula, including ordinary cross-products.
Whenever all divisions work at n, the specialized denominator is a
unit at p by induction. A zero numerator at the specialization
annuls every contribution on which the rule works. If this is the
only rule, the three readings then give no nomination. A failed
required division ends this version of the procedure.

With depth g, the absolute log base two of each nonzero component
is bounded above by \((N+101)2^g\), since one gate at most doubles
the prior bound and adds one. For a nonzero specialized numerator,
the large primes it can cancel must divide that same fixed integer.
The previous missing-row argument applies when
\((N+101)2^g\le3275000 T\,2^{221243946}\). It allows
\(g=221243951\). More generally, allow arbitrary selection at each
rank from a prechosen library of at most \(2^{64}\) rules with
**nonzero** specialized numerators. The product of the numerators
still gives the bad-row bound after adding 64 to g. Hence one needs
maximum depth at least 221,243,888. This is an arithmetic depth
bound. A formula with a formal zero branch that selectively drops
positions or a method computing only the three outputs needs
separate treatment. The reduced replay checked 51,839 whole-label
specializations and skipped one nonunit division.
[Specialization argument](grid_radial_multinomial_height.md#a-program-allowed-to-depend-on-k)

## Reduced calculations

Take \(q=83\cdot137,\ W=30030,\ T=3\). Across all 17,280 admissible
labels, the nonzero residues of C identified exactly the 4,529 FLINT
primes. The lcm of composites had 231,820 bits. The following times
are one CPU run, with the same label set in both rows.

| b | Constructed bits | Build | Remainder tree | Direct primality |
|---|---:|---:|---:|---:|
| 0 | 442,005 | 98 ms | 19 ms | 3.9 ms |
| 1 | 373,405 | 71 ms | 15 ms | 2.4 ms |

For each b the replay used the same 203 reduced batches with at most
two distinct primes, including repeated rows. It recovered the 49 empty,
89 single and 65 double cases and verified every positive by the order
certificate. Omitting the marked-label lcm left 7,637 and 8,724
composites visible. There were 129 and 140 batches with a prime and
at least two such composites. All lost every prime nomination. Another
600 synthetic checks at the full rank range included adjacent final
indices, both endpoints and signed errors of one unit in each reading.
The full-size fractions have yet to be produced.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_flat_locator.py
~~~
