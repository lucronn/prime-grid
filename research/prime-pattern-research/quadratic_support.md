# How many points survive both conditions?

## Protocol · 2026-12-18

Use the original random accepted start of the
[one-layer family](quadratic_single.md) with no
extra residue at 17. Let \(H\) count positive
\(x^2+8y^2=N_s\) representations over all \(R\) slots,
equivalently normalized Gaussian tuples on the exact
shell in all signed groups together. The isolated
bilinear-filter rank argument used points strictly
below the shell. Test the opposite possibility for
the intersection itself.

Try to certify \(E[H\,1_{\mathcal G}]<2^{45}\), with
a stretch target \(2^{36}\), where \(\mathcal G\)
excludes the event of any \(w^2\mid N_s,\ w>2^{100}\).
Require a separate proof that this exceptional probability
is less than \(2^{-60}\). Quantify a time-limited,
output-sensitive search using Markov and the existing
schedule. Count discarded tuples, the start law and
all independent proof work. No selection credit unless
an actual generator fits the budget.

* Bound the number of representations by divisors
  supported on primes \(1\bmod8\), with a sieve for
  exact first powers of primes \(7\bmod8\). Test a
  weighted subset inequality on the distinct prime
  factors. Optimize near exponent \(3/8\) and weight
  \(6/5\). Require a finite certificate valid for all
  numbers of factors. Charge repeated powers separately.
* Average the two-dimensional congruence-lattice
  discrepancies over all necessary moduli. Check the
  homogeneous shortest-vector count, affine discrepancy,
  the exact residue densities and the Selberg weights
  on small instances. Carry the original roughness and
  coprimality conditions through the average.
* Try a Selberg cutoff near \(X^{0.026}\) with the
  entire squared level charged. Use character products
  at real arguments greater than one to bound the main
  term. Check Euler factors at each odd residue class.
  Keep constants and exponent margins reproducible
  without constructing target integers. No GPU, Colab
  or predictive data.

### Refinement after the first certificate

The Markov and cyclic subset factors passed at 21.01
and 12.61. Test a coupled inequality on partitions
of sizes \(j,j,t-2j\) proposed in independent review.
Keep weight \(6/5\), add only disjoint corrections,
and require a factor below 10. Price a full stream
of slope indices that flips one bit per representation.
A complete stream can use the probability of **any**
prime instead of paying for an adaptive query schedule.
Charge overflow of the stream and its complete
construction, including empty states.

## Result

Write \(X=2^{166096422}, F=2^{110730950}, B=2^{25}\),
\(R=13332059,\ A=Fa-1,\ Z=\sqrt F Lb\), with the
[original sampling rectangle](quadratic_single.md).
Let \(U,V\) be its numbers of integers in \(a,b\)
and \(W=UV>X^{0.849}\). Use one random accepted start.
For the entire block,
\[
 \Pr(\mathcal G^c)<2^{-60},\qquad
 E[H]<9,934,000,000<2^{34}.
\]
These are analytic upper bounds, with no assumption
about how many primes the block contains. They also
bound the number of ones in the exact normalized
row-column intersection table, hence its rank. The
bound says nothing about finding the occupied entries
from the inputs. The [finite certificate](quadratic_support.py)
checks the constants below.

### Large squares and acceptance

The previous middle-square argument for
\(2^{100}<w\le X^{4/5}\) used only \(w^2\mid N_s\).
It already charges every such square with block loss
below \(1.77\cdot10^{-20}\). For larger \(w\), allow
every positive cofactor \(r<X^{2/5}\). Each permits
at most \(4(X/F+1)\) choices of \(w\) by
\(w^2r=1\bmod F\). The primitive ideal count in
\(\mathbb Z[\sqrt2]\) is at most \(2^{\omega(N_s)}
\le X^{2/25}\), since every factor exceeds \(B\).
Keep the previous 32 choices of generator, \(21R\)
conditioning and union charge. The exponent margin
\(0.849-2/5-1/3-2/25\) exceeds five million bits
at this \(X\). These bounds give the stated loss.

Put \(\rho_0=\prod_{3\le p\le B}(1-1/p)>1/16\)
over primes. The first gcd, roughness of \(A\),
succeeds with probability at least
\(\rho_0(1-2^{-100})\). Given roughness, an odd prime
\(B<p\le2^{100}\) divides both \(A,b\) with probability
at most \((1+2^{-190})/p^2\), by complete periods of
the odd primorial times \(p\) for \(a\) and of \(p\)
for \(b\). The spare bits in both intervals exceed
six million. For larger primes fix \(A\), with at
most \(n/100\) such divisors where \(n=\log_2 X\).
Each removes at most \(2^{-100}+1/V\) of the \(b\)'s.
Total second-gcd loss is below \(3\cdot10^{-8}\).
Consequently dividing the main term by acceptance costs
less than \((1+4\cdot10^{-8})/\rho_0\).

### Including the exceptional starts in the expectation

For the stronger full expectation result let
\(\mathcal G_*\) allow square parts through \(w=2^{20000}\).
The middle-square tail now starts at \(2^{20000}\)
and contributes at most \(21R(5\cdot2^{-19200}
+2^{-20000})\) with ample room for the large-square
terms. Thus \(\Pr(\mathcal G_*^c)<2^{-18000}\).

For one slot write \(t=\Omega(N_s)\), with multiplicity.
The product of its \(\lfloor t/4\rfloor\) smallest
prime factors is at most \(N_s^{1/4}<\sqrt X\).
Consequently
\[
 \tau(N_s)^2\le4^t\le64
 \sum_{\substack{d\mid N_s\\d\le\sqrt X}}256^{\Omega(d)} .
\]
For fixed \(a\), divisors on accepted starts are
coprime to \(A\). They have at most \(2^{\omega(d)}\)
roots in \(b\bmod d\). Since \(\sqrt X<V\), counting
them before dividing by acceptance costs at most
\(2\cdot2^{\omega(d)}/d\). The resulting second
moment is at most
\[
 64\cdot42\prod_{B<p\le\sqrt X}
 \left(1+\frac{512}{p-256}\right)
 \le64\cdot42\,\exp(513\cdot20)<2^{16000}.
\]
Here the explicit inverse Mertens bound at \(\sqrt X\)
is below \(\log X<e^{20}\), and all primes were
allowed for an upper bound. Cauchy–Schwarz gives an
extra contribution below \(2^{-1000}\) per slot on
\(\mathcal G_*^c\). This step strengthens the initial
truncated result and removes an exception from the
expected support bound.

### A weighted small-divisor bound

Every prime of \(N_s\) is \(1\) or \(7\bmod8\).
Let \(n_+\) be the part supported on the first class.
The [norm allocation count](quadratic_heath.md) is
\(\tau(n_+)/2\) when every prime of the second class
has even exponent, and zero otherwise. For an upper
bound we need only forbid **exact first powers** at
primes \(7\bmod8\) in a chosen sieve.

Set \(z=6/5,\ D=2^{60000}X^{3/4}\). On \(\mathcal G_*\),
\[
 \tau(n_+)\le 9.88\sum_{\substack{d\mid n_+\\d\le D}}
 z^{\omega(d)} .
\]
Indeed write \(n_+=PS\) with \(P\) the product of all
prime powers of exponent at least two and \(S\)
squarefree. Then \(P\le2^{60000}\) since
\(e\le3\lfloor e/2\rfloor\) for \(e\ge2\).
Include all divisors of \(P\), of total weight
\(\prod_{p^e\parallel P}(1+ze)\ge\tau(P)\).
For \(S\) it suffices to keep divisors of size
at most \(S^{3/8}\).

Let \(t=\omega(S)\). For \(0<j\le3t/8\) let
\(f_j\) be the fraction of \(j\)-subsets with log
sum at most \(3/8\) of the total. Markov gives
\(f_j\ge1-8j/(3t)\). For \(m=2,\ldots,8\) take a
uniform permutation, repeated cyclically. Draw \(m\)
successive groups of \(j\) entries from this list.
Every group is uniform, each entry appears at most
\(r=\lceil mj/t\rceil\) times, and at most
\(\lceil8r/3\rceil-1\) groups can exceed the threshold.
Take the largest resulting lower bound \(c_j\) on
\(f_j\), including Markov.

There is a further correction. For \(t/3<j\le3t/8\)
split a permutation into sizes \(j,j,k=t-2j\).
At least one is good, giving \(2f_j+f_k\ge1\).
The pairs of indices are disjoint. In the sum of
the bounds weighted by \(w_j=\binom tj z^j\), add
\[
 \min(w_j/2,w_k)\max(0,1-2c_j-c_k)
\]
per pair. Include the empty subset at weight one.
The following maxima are over the indicated finite
range. At the last length the lower sum exceeds
\(2^t\). Split any larger list into blocks of that
length and a remainder. Combining good subsets of
the blocks preserves the threshold and multiplies
weights, so the same ratio works for every length.

| Bound | Last length | Worst length | Upper ratio of \(2^t\) to lower sum |
|---|---:|---:|---:|
| Markov | 172 | 32 | 21.008 |
| Cyclic grouping | 112 | 29 | 12.602 |
| Disjoint corrections | 112 | 13 | 9.875 |

### Averaging the two-dimensional lattice discrepancy

For an odd modulus \(d\) supported on split primes
above \(B\), each root \(r^2=2\bmod d\) gives an
affine lattice \(Fa-1=r\sqrt F Ls b\bmod d\) of index
\(d\). The accepted points with \(d\mid N_s\) are
covered by these branches. The coefficients \(F,Ls\)
are units at such primes. Divide the coordinate axes
by \(U,V\), respectively. Write \(\lambda\) for the
shortest nonzero sup length of the resulting difference
lattice. In a half-open unit square the count differs
from \(W/d\) by at most \(1+4/\lambda\).

For this last claim, draw the lines parallel to a
shortest vector \(v\), parametrized by \(\det(v,x)\)
at spacing \(\Delta=d/W\). The chord length in units
of \(v\) is unimodal with variation at most \(2/\lambda\)
including endpoints. The lattice sum of these lengths
differs from the area term by at most that variation.
Rounding on each line adds at most \(1+2\lambda/\Delta\).
Use \(\lambda^2\le\Delta\) by Minkowski. A sublattice
has at least the same shortest length, so the error
bound also applies after adding congruences, with its
own determinant in the main term.

Here is a uniform sum of these errors for \(d\le J\)
and \(T=1+\log X<2^{27}\). Let \(C(t)\) count
modulus-root pairs with \(\lambda\le t\), \(0<t\le1\).
For a shortest integer difference \(g(x,y)\) with
\((x,y)=1\), one has \(g\mid d\), since otherwise
replacing \(g\) by \(\gcd(g,d)\) shortens the vector.
Then \(d/g\) divides
\[
 K=F x^2-2L^2s^2 y^2\ne0,\qquad
 |K|\le X^{4/3}t^2/g^2 .
\]
The bound uses the rectangle widths, \(s<2R\) and
\(F=4X^{2/3}\). For a given \(d/g\), \(y\) is a unit
modulo it by primitivity. The root is determined there
and has at most \(2^{\omega(g)}\) lifts. Pair divisors
of the part of \(|K|\) supported on allowed primes with
their complements. It suffices to count twice the number
of such divisors \(e\le X^{2/3}t/g\).

For each \(e\) and root, the primitive \((x,y)\) in
the centered box of radii \(Ut/g,Vt/g\) number at
most \(2+12Wt^2/(g^2 e)\). After scaling to radii one
the central line contains at most two primitive points.
If the shortest length is \(\delta\le1\), other lines
number at most \(4\delta/\Delta'\) and have at most
\(1+2/\delta\) points each, where
\(\Delta'=eg^2/(Wt^2)\). A longer shortest vector
gives no nonzero points. Summing first over \(e\)
and then \(g\), using \(2^{\omega(k)}\le\tau(k)\),
\(\sum_{k\le x}\tau(k)\le x(1+\log x)\),
\(\sum_{k\le X}\tau(k)/k\le T^2\) and
\(\sum\tau(k)/k^2<3\), gives
\[
 C(t)\le4X^{2/3}tT^3+72Wt^2T^2 .
\]
Also \(C(t)\le JT\). Integrate \(C(t)/t^2\)
from \(1/V\) to one, bounding the quadratic term by
the minimum with \(JT\). Thus the total discrepancy is
at most
\[
 E(J)=5JT+16X^{2/3}T^4+68\sqrt{WJ}\,T^{3/2}.
\]
In particular \(E(DY^2)/W<2^{-3870000}\) at
\(Y=X^{0.026}\). The weighted sum below uses this
with every sieve factor included.

### Sieve and total cost of the expansion

Sieve the bad event \(v_q(N_s)=1\) for
\(B<q\le Y,\ q=7\bmod8\).
For a root \(r\bmod q^2\) put \(v=A-rZs\).
Its contribution is
\[
 [q\mid v]-[q^2\mid v]-[q\mid v,b]+[q^2\mid v,\ q\mid b].
\]
This is the condition \(q\parallel v,\ q\nmid b\).
The two root events are disjoint, giving density
\(\delta_q=2(q-1)^2/q^3\). All four terms lie in the
root branch modulo \(q\). Write
\(g(q)=\delta_q/(1-\delta_q)\), extended multiplicatively
to squarefree products of these primes. Use the
[Selberg square](quadratic_prefix.md) supported through
\(Y\), with coefficients of magnitude at most one.
The independent main term is \(1/G\) for
\(G=\sum_{e\le Y}g(e)\) on that support. The square
majorizes the indicator of avoiding every bad event.
Also multiply by the nonnegative Bonferroni upper
sum through order 128 for avoiding \(p\mid A\) at
the wheel. Its independent density is at most
\(\rho_0+3^{129}/129!\), since the reciprocal sum
over odd wheel primes is below \(\log16<3\).

The least common multiple \(e\) of two Selberg indices
is at most \(Y^2\), with at most \(3^{\omega(e)}\)
ordered decompositions. For each of its root choices
there are at most \(4^{\omega(e)}\) sublattices.
The factors \(d\) and \(e\) in the base lattice of
index \(de\) are separated by their classes modulo
eight. Every added wheel condition is another sublattice.
There are at most \(129B^{128}\) such terms. Hence
the discrepancy relative to \(W\) is bounded by
\[
 2^{-3870000}\,
 (6/5)^{\log_2 D/25}\,12^{2\log_2 Y/25}\,129B^{128}
 <2^{-1300000}.
\]
The wheel density cancels on conditioning. The total
main term allowance for this cancellation and the
second gcd is \(1+10^{-6}\), including the negligible
absolute discrepancy in the final numerical bound.

### Euler bounds

For \(a=1,7\) write
\(P_a(s)=\prod_{p=a\bmod8}(1+p^{-s})/(1-p^{-s})\)
and \(Q_a\) for the same product over \(p>B\).
All products here use \(s>1\). With the three
nonprincipal characters \(\chi_2,\chi_{-1},\chi_{-2}\)
on the odd classes modulo eight, let \(L_j=L(s,\chi_j)\).
Orthogonality on the logarithmic Euler coefficients gives
\[
 P_1(s)=\frac{\sqrt{\zeta_{\rm odd}(s)L_2 L_{-1}L_{-2}}}
                    {\zeta_{\rm odd}(2s)},\qquad
 P_7(s)=\sqrt{\frac{\zeta_{\rm odd}(s)L_2}{L_{-1}L_{-2}}}.
\]
Indeed the character sum picks out \(p^k=a\bmod8\).
Even powers contribute only to class one.

For \(0<t\le1.1\cdot10^{-6}\) at \(s=1+t\),
use \(1/(2t)\le\zeta_{\rm odd}(s)\le(1+t)^2/(2t)\)
by the integral test and removal of two.
The finite certificate uses the first 100,000 integers
for each character at one, with tail at most
\(2/100000\) by bounded partial sums. Partial summation
on \(\log k/k^s\) gives \(|L'_j(s)|<4\). Thus
\(0.623<L_2<0.624,\ 0.785<L_{-1}<0.786,\
1.110<L_{-2}<1.111\). The odd terms through 2,047
give \(\zeta_{\rm odd}(2s)>1.233\).

The 515,714 and 516,013 wheel primes in classes one
and seven give integer log lower sums
853,520,605,535 and 1,200,046,635,626 in units of
\(10^{-12}\), by flooring \(2/p\) and \(2/(3p^3)\)
separately. The remaining powers and rounding cost
less than 0.000084 in each logarithm. Shifting from
one costs at most \(t(49/48)\log B\) times that
class's log product at one, by differentiation.
This bounds the class-one wheel product below by
2.347 and the class-seven product between 3.320 and
3.321 throughout the needed range.

The numerator of the weighted divisor average is
\[
 \sum_{d\le D}\frac{(2z)^{\omega(d)}}d
 \ \le\ e^{0.6} Q_1(1+0.6/\log D)^z < 18400 ,
\]
where \(d\) uses only primes \(1\bmod8\) above \(B\).
This is Rankin's bound and \(1+zu\le(1+u)^z\).
The prime powers are included. The indicated \(Q_1\)
is below 2165. For \(E(t)=\prod_{q>B,\ q=7\bmod8}
(1+g(q)q^{-t})\), extending the local formula to
all such primes, \( (1-8/B)Q_7(1+t)\le E(t)\le Q_7(1+t)\).
The local difference is bounded by \(8/q^2\) using
\(2/q-4/q^2\le g(q)\le2/q\). Rankin's bound on the
tail now gives
\[
 G\ge E(3/\log Y)-e^{-1.5}E(1.5/\log Y)
 > (1-8/B)179-255e^{-1.5}>122 .
\]
Putting everything together gives at most
\((9.88/2)(18400/122)(1+10^{-6})+2^{-1000}<745.05\)
representations per slot in expectation.
Multiplication by \(R\) gives the announced result.

### Price of a complete output stream

Suppose an algorithm could emit one slope index per
normalized representation, including repeated slopes.
Each output flips one bit of a 1,666,508-byte array.
After the stream ends choose a set bit and apply the
base-two proof, discriminant check and independent replay.
Stop unsuccessfully on overflow. There is no need to
repeat this stream for the 129 or 32 separate queries.

Under the [previous moment assumptions](quadratic_heath.md)
on the **true prime count** \(K\), the chance of at least
one prime is at least \(47/80\). Indeed for \(j=2,3\),
\[
 [K>0]\ge(2jK-K(K-1))/(j(j+1))
\]
by the nonnegative product \((K-j)(K-j-1)\) for
integer \(K>0\). Use \(j=2\) below mean \(20/11\)
and \(j=3\) above. Check endpoints by concavity.
Charge \(1/5000\) for any false parity, \(2^{-100}\)
for sampling and Markov's bound for the full count
exceeding the cap.

| Stream cap | Overflow loss, upper | Conditional success, lower | Time per output at cap |
|---:|---:|---:|---:|
| \(2^{37}\) | 0.072273 | 51.5027% | 146.65 µs |
| \(2^{38}\) | 0.036137 | 55.1163% | 73.32 µs |
| \(2^{45}\) | 0.000283 | 58.7017% | 0.573 µs |

The timing uses the previous 233.276-day selection
allowance after two proof paths, construction, sampling,
other reserves and retries in the 1 ms doubling scenario.
It includes every rejected state and all computation
between outputs. The cap is a total time budget divided
by a count, not a measured latency. Materializing four
full coordinates per output alone would move up to
about 41.5 MB each. A viable method must confront both
the cost of finding a populated cell and data movement.
No such generator is demonstrated.

### Verification

Run [quadratic_support.py](quadratic_support.py) with
the [one-core Python command](quadratic_prefix.md).
Checks covered 114 primitive boxes, 8,958 affine shifts,
1,205,763 pairs modulo squared sieve primes and four
exact Selberg sums. The separate prime-researcher replay
used \(F=16,L=7,s=3\), odd coprime moduli below 520,
box dimensions \((9,23),(7,47),(20,80)\) and shifts
\(0,1,3,5\). Its 1,164 discrepancy checks and 291
primitive bounds passed. A second test at \(L=1\),
\(s=1,3,5,9,11\) and moduli through 2,000 checked 246
nonprimitive shortest vectors. On the M4 the first
certificate used 0.91 wall and 0.83 CPU seconds, peak
49,217,536 bytes. Rechecking the refined constants
and partition bound used another 0.28 CPU seconds.
The full expectation refinement used 0.46 CPU seconds
to rerun the constants and subset certificate.
