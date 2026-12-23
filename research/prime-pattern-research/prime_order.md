# A balanced cut in every binary order

Put \(J=2^m\), \(330000000\le m\le332192830\).
Take \(J/2\le i<J\) and write
\(i=r+c\), assigning the fixed leading one to either side.
Partition the \(m-1\) free bits in any way between the
rows and columns with sizes differing by at most one.
At the lower endpoint the sizes are \(164999999\) and
\(165000000\), in either order. All probabilities
below use independent uniform free bits. The
[prime density lemma](prime_rank.md) gives retained prime
mass at least \(2^{-28}\) for \(24i+7\) on this interval.

**Result.** In every such split the prime indicator and the
primitive parity indicator have rank above \(2^{111}\)
over every field. The same bound holds under any mask
retaining this much prime mass. The assertion
concerns the whole coefficient array at a balanced cut.
The [ordinary parity argument](prime_rank.md) uses the
residue estimate below with an additional count of crossings.

## The residue estimate and the minor

For this particular split there exists a squarefree \(P\)
with 150 prime factors, each in \([1000,2^{1447}]\), and
\(\log_2 P<30000\). From the row and column sets we
can remove a combined fraction below \(2^{-40}\) so that
each remaining residue bucket modulo \(P\) on either side
has size at most \(1.022^{150}/P\) times the original side size.
The proof below chooses the factors without any prime labels.

The estimate also applies to \(24r+7\) and \(-24c\), since
24 is a unit. On taking products, the loss on all prime
cells together is at most the sum of the two losses.

At each \(q\mid P\) color a prime cell by the unordered
pair of these residues modulo \(q\). The residues differ,
since the prime \(24i+7\) exceeds every \(q\). Thus there
are at most \(P^2/2^{150}\) colors. Within a color each
orientation vector specifies both ordered residues modulo
\(P\), so its mass is at most \(1.022^{300}/P^2\).
Some color therefore has at least
\[
  (2^{-28}-2^{-40})\,2^{150}/1.022^{300}
\]
distinct orientations. Keep the more numerous parity of
the orientation vectors, using the smaller member first
as the reference at each prime. This leaves over \(2^{111}\)
vectors. Take one prime cell for each. Any two differ at
two or more coordinates. At each such coordinate both
crossings are divisible by \(q\). This ensures distinct
rows and columns and gives at least two distinct prime
factors on each crossing. Both the prime bit and the
[primitive parity](eta.md) vanish there. The selected
submatrix is diagonal with nonzero diagonal, also for
arbitrary nonzero weights on these primes.

## Finding a new prime for both sides

In the construction \(P\) denotes the product so far,
initially one. All logs without a subscript are natural.
Try a prime ceiling \(X=2^\ell\), with \(\ell\ge12\).
The unused primes \(1000\le q\le X\) have total weight
\[
  \sum_q \frac{\log q}{q} \ \ge\ \ell\log 2-8.2 .
\]
Indeed \(\log(X!)\ge X\log X-X\) by integration and
\(\log(X!)\le X\sum_{p\le X}\log p/(p-1)\) by counting
prime powers. Deduct \(\sum_p\log p/[p(p-1)]\) and the
weights of all primes below 1000 plus at most 149 further
primes. The largest possible removed sum uses the primes
through 2099. The certificate bounds the correction sum
through 5000 and adds \(2(\log5000+1)/5000\) by integrating
\(2\log x/x^2\) for the tail. Including the initial one,
the deduction is below 8.115.

Write \(d=\lceil\log_2 P\rceil\), \(h=d+\ell+10\),
\(N=\lfloor(m-1)/2\rfloor\), \(M=\lfloor N/h\rfloor\). On each
side separately order its bit positions by significance
and group them into \(M\) disjoint blocks of \(h\) chosen
bits. A block may have gaps. If \(w_i\) counts the positions
from its first to last chosen bit inclusive, the spans
on one side are disjoint and
\(\sum_i w_i\le m-1\le 2N+1\). In particular their mean is
at most \(2h+2h/M\).

Independently condition each block on its own residue
modulo \(P\). Given that residue, let \(\nu_i\) be its
law modulo \(q\), and \(C_i=q\sum_z\nu_i(z)^2\). The
expectation of \(C_i/q\) is the chance that two independent
draws from the same random residue class agree modulo \(q\).
The chance of literally equal draws is at most \(P/2^h\),
by summing one contribution \(2^{-h}\) per occupied class.
Each unequal pair has a difference divisible by \(P\).
After removing the common binary shift of the block and
dividing by \(P\), the absolute difference lies between
one and \(2^{w_i}/P\). All candidate primes at which they
agree divide this integer. Consequently
\[
 \sum_q \frac{\log q}{q}\,\mathbb E C_i
 \le w_i\log 2-\log P+\frac{P}{2^h}\sum_{q\le X}\log q .
\]
Here the sum of prime logs is below \(2X\) by summing
the bound from \(\binom{2m}{m}\le 4^m\) on successive
dyadic intervals \((m,2m]\). Thus the last term is below
0.002. Averaging over blocks on each side gives the budget
\[
 D(d,\ell)=(d+2\ell+21+2h/M)\log 2+0.002 .
\]
If \(b\ge d\) is the certified bit ceiling, use the same
formulas with \(b\) in place of \(d\) and \(164999999\)
in place of \(N\) to upper bound \(D\) and lower bound
\(M\). Averaging the **sum** of the two
sides' costs ensures one common new prime with
\[
 \frac1M\sum_i\mathbb E C_i\le K\quad\text{on each side},
 \qquad
 K=\max\left(30,\frac{2D(b,\ell)}{\ell\log 2-8.2}\right).
\]
The certificate rounds this last bound upward using
rational bounds on \(\log 2\).

## Fourier concentration from two ordered pairs

For a probability law \(\nu\) on \(\mathbb F_q\), use
\(\widehat\nu(t)=\mathbb E e^{2\pi itZ/q}\), \(Z\sim\nu\).
Orthogonality gives \(\sum_t|\widehat\nu(t)|^2=C\).
Put \(\rho(t)=\sqrt{1-|\widehat\nu(t)|^2}\). This is
subadditive, since it equals the \(L^2\) norm of
\(e^{2\pi it(Z-Z')/q}-1\) divided by \(\sqrt2\) for an
independent copy \(Z'\), and the factors have modulus one.
Order the pairs of nonzero frequencies \(\{t,-t\}\)
by increasing \(\rho\). For \(j=1,2\) and \(C\le300\),
the \(j\)-th value satisfies
\[
 \rho_j\ge u=\frac{4j}{3(C+2j-1)} .
\]

To see this, suppose \(\rho_j<u\). The first \(j\) pairs
and zero have \(k\)-fold sumset of size at least
\(\min(q,1+2jk)\) by Cauchy–Davenport. For completeness,
if two nonempty sets of sizes \(a,b\) have \(a+b>q\),
every translate of the negative second set meets the first.
Otherwise, if their sumset lay in a set \(S\) of size
\(a+b-2\), the polynomial \(\prod_{s\in S}(x+y-s)\)
would vanish on their product. Its \(x^{a-1}y^{b-1}\)
coefficient is \(\binom{a+b-2}{a-1}\ne0\bmod q\).
Reduction by the two monic polynomials vanishing on the
individual sets preserves this coefficient by total degree,
yet leaves the zero polynomial by interpolation. Iterating
the resulting sumset inequality gives the stated size.

For \(k\le1/u\) the size bound is unsaturated since
\(1+2j/u<1000\). All those frequencies have
\(\rho<ku\). Counting in order of increasing \(\rho\),
there are \(2j\) additional places available at each step,
so
\[
 C\ge1+2j\sum_{k\ge1}(1-k^2u^2)_+
 >1+2j(2/(3u)-1)=C .
\]
The strict inequality follows by integrating the decreasing
function from zero and removing its value at zero.

Define \(Y=(3-2C/K)_+\). For \(K\le200\), positive \(Y\)
implies \(C<300\). The tangent to \((C+2j-1)^{-2}\)
at \(C=K\), together with \(-\log|\widehat\nu|\ge\rho^2/2\),
gives for both pairs, including the trivial case \(Y=0\),
\[
 -\log|\widehat\nu|_j \ \ge\
 \frac{8j^2Y}{9K^2(1+(2j-1)/K)^3}.
\]
Indeed the tangent numerator over \((K+2j-1)^3\) is
\(3K-2C+2j-1\), at least \(KY\) when \(Y>0\).

## From block residues to all 150 primes

The independent block scores \(Y_i\) lie in \([0,3]\)
and their average expectation is at least one. Thus
\[
 \Pr\left(\sum_iY_i<0.84M\right)
 \le \exp(-2(0.16)^2M/9).
\]
This is Hoeffding's bound. The log moment generating
function of a centered score has second derivative equal
to a tilted variance at most \(9/4\). Integrating twice,
multiplying over blocks and optimizing the exponential
Markov bound gives the displayed inequality.

Condition on all the old block residues and on any
leftover bits. On the good event the new residue of the
whole side has point masses at most \(1.022/q\). Here
are the details. Fourier inversion bounds the excess over
one in \(q\) times a point mass by the sum of products of
the nonzero Fourier magnitudes of the blocks. Sorting
each list decreasingly can only increase the sum. Indeed
write each magnitude as an integral of threshold
indicators. The size of an intersection of threshold sets
is at most the smallest set size, achieved by aligned lists.

The first pair contributes at most twice the product
bound for \(j=1\). In the remaining sum reserve any two
blocks with positive scores. Their Fourier magnitudes
have sum of products at most 300 by Cauchy–Schwarz and
Parseval. For every other block use the \(j=2\) bound.
The two reserved scores total at most six. With
\(30\le K\le200\) and \(M/K^2\ge6.7\), the total excess is
at most
\[
 2\exp\left(-\frac{8\cdot0.84\cdot6.7}{9(31/30)^3}\right)
 +300\exp\left(-\frac{32\cdot0.84(6.7-8/30^2)}
                       {9(33/30)^3}\right)
 <0.022 .
\]

For clarity, earlier good events need not be determined by
later block residues. Start with unit mass modulo one.
If the retained subdistribution on old residues is \(p^*\),
assign to the new CRT pair \((a,z)\) the mass
\[
 p^*(a)\Pr(\text{new residue }z\text{ and good scores}
              \mid\text{old total residue }a),
\]
using zero at unoccupied \(a\). The conditional probability
is at most \(1.022/q\) since the detailed conditioning
already fixes \(a\). This rule remains dominated by the
actual law and loses at most the unconditional probability
of bad scores at each stage. It may be applied to both
sides even when all the blocks change between stages.

Finally, multiply each retained residue mass by the
original side size and round down to an integer. Choose
that many actual strings from each bucket. This loses at
most \(P/2^N\) more mass per side, below \(2^{-100}\).

## Certificate

Run [python3 -B prime_order.py](prime_order.py) with
assertions enabled. Start with \(b=0\). At each step use
the first integer \(\ell\ge12\) for which
\(K\le200\) and \(\lfloor N/(b+\ell+10)\rfloor\ge6.7K^2\),
using \(N=164999999\) throughout the certificate.
Then increase \(b\) by \(\ell\). The same schedule works
through the upper endpoint since the actual block count
can only increase for a given \(h\). The calculation uses
rational bounds on logarithms and the positive Taylor
series for the exponential. Only the printed summaries
are rounded. The final bit ceiling is 22,339, the maximum
prime width is 1,447, and the minimum block count is
7,382. Using just 7,000 blocks bounds the sum of the 300
failure probabilities by \(1.53\cdot10^{-15}\).
The bound on the Fourier excess is below 0.02157.
The certificate establishes existence for each split.
It requires neither the auxiliary primes themselves nor
any primality tests on the large array.
