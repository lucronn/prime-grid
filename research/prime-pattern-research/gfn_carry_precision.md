# Predicting a carry after a power with missing input digits

## Protocol · December 21, 2026

The [constant gap](gfn_carry_gap.md) gives an inexpensive
witness once the multiplier is available. Can a truncated
powering state predict the next such bit? At a physical
prime \(p=1+B^L\), study the sign of the actual carry
\(w(a x^e)\) where x is a uniform nonzero input, a is
any fixed unit and \(2\le e\le2^{3L}\). The input
digits are the L base-B digits of \(x-1\). Include
adaptive queries where at least one whole digit is
unread on every path. Compare with directly reading
digits of the final output. A hypothesis about a uniform
intermediate state does not label the particular powers
of three on the candidate list.

* Predict near-zero pair correlations for distinct filled
  digits, averaged over all remaining digits, by smoothing
  the L middle-third intervals and bounding polynomial
  sums over a prime field. Use a signed three-state transfer
  to bound the zero-frequency term. Target absolute error
  below \(2^{-100}\) for up to three arbitrary omitted
  positions when comparing distinct completions. Derive
  an accuracy bound for adaptive omissions. Check the
  Fourier norm, discrepancy, power limit and union over
  choices by rational inequalities.
* Check the exact transfer at all even B through 64, 16
  and 4 at L two, four and eight with three excluded,
  by literal enumeration on both prime and composite N.
  On the primes, use exponents 2, 3, 4, 5, 8 and 16
  below p and multipliers one and three. Freeze one or
  two missing digits, checking every choice. Compute
  the optimal conditional prediction and its second
  moment, verify the pair decomposition, and compare an
  adversarial selection of the missing set to the bound.
  Include an explicit optimal adaptive decision tree on
  the smallest rows with p at most 300. Check the need
  for nonproportional forms and the failure of any
  assertion uniform over all exponents.
* No ranking fit, target power or GPU use. These controls
  validate identities, not physical distribution estimates.
  Require an actual reduction in the matched search costs
  for any improvement credit.

### Refinement after the first check

The full-digit controls passed. Increasing the smoothing
depth from 272 to 320 bits improves the error target to
\(2^{-130}\). Test a more realistic truncation that leaves
just the lowest bit or the lowest four bits of selected
radix digits unread. Allow the omitted positions to depend
on the observed digits. Check a counting argument over
subsets of omissions against exact optimal adaptive trees.
Reveal all high parts for free at the start, then reveal
a low group per query. Use the previous prime rows up
to 4,100 with L at most four, all the same exponents
and multipliers, group widths one and two when supported
by B, and every positive omission count. Check every
subset size up to that count. For physical margins take
any 130 groups of width one or 30 groups of width four.
Treat a failure to preserve near-zero correlations on
conditioning as a rejection of the stronger result.

## One more square changes the precision needed

Write \(z(y)=(-1)^{w(y)}\) with \(w(0)=0\) and the
[tripling carry](gfn_carry_period.md#actual-tripling-phase)
on nonzero residues. At a physical prime take x uniform
on \(1,\ldots,p-1\). All digits below refer to the word
\(x-1\). For a divisor g of B, reveal all digits with
their residues modulo g suppressed, i.e. reveal the
quotients by g. The low groups are mutually independent
and uniform.

For \(z(x)\) alone these data suffice except with probability
at most \(2gL/B\). Each rotation uses the leading digit
of the corresponding fraction. With a block of g possible
leading digits the answer is fixed unless the interval
contains one of the two middle-third endpoints. There are
at most two such intervals per rotation. In particular
all the low four bits of **every** digit may be omitted
with error below \(2^{-11}\) by choosing any completion.

For the sign \(z(a x^e)\) with fixed a nonzero and
\(2\le e\le2^{3L}\), allow a predictor to choose which
remaining groups to read adaptively, with unlimited
computation. If every path leaves at least m groups
unread, its success probability under this uniform input
model is at most
\[
 \boxed{\frac12+\frac12
 \sqrt{\frac{\binom Lj}{\binom mj}
                  \left(g^{-j}+2^{-130}\right)}}
 \qquad(1\le j\le\min(m,130)).
\]
It can choose a different set on every path. If the j
omissions are fixed beforehand the binomial ratio can
be replaced by one. Randomness internal to the predictor
is allowed by fixing the coins first.

* Leave any one whole digit unread, adaptively. Success
  is below **50.196%**. With three whole digits unread,
  the advantage over a coin is below \(1.22\cdot10^{-8}\).
* Leave the last bit unread on at least three quarters of
  the digits. The advantage is below \(2.54\cdot10^{-12}\)
  using \(j=130\). If the same 130 positions always have
  that bit hidden, the advantage is below \(1.92\cdot10^{-20}\).
* Leave the low four bits unread on at least one quarter
  of the digits. Using \(j=30\), the advantage is below
  \(4.66\cdot10^{-10}\). This includes e equal to two.

This is a statement about information from the specified
digit queries. The exponent range includes a chain of
up to \(3L=25,165,824\) squares. A known deterministic
intermediate residue and a uniform input are different
models. The calculation gives no prime-density estimate
and no lower bound on multiplication time.

## A flat additive spectrum from three carry states

Use the normalized discrete Fourier transform on the p-grid,
writing \(e_p(t)=\exp(2\pi i t/p)\). For every frequency,
\[
                       |\widehat z(k)|\le 3(.92)^{L/2}+1/p .
\]
For \(|v|=1\) put
\[
 T(v)_{cc'}=\frac{(-1)^c}B
       \sum_{\substack{0\le d<B\\\lfloor(3d+c)/B\rfloor=c'}}v^d
         \qquad(c,c'=0,1,2).
\]
The twisted digit product for nonzero x is the trace of
the successive matrices \(T(e_p(-kB^i))\), low digit
first, followed by the permutation \(c\mapsto2-c\).
There is an overall phase \(e_p(-k)\) for the shift from
the word to x. Each word v has just one consistent initial
carry. Indeed \(\lfloor(3v+c)/B^L\rfloor=2-c\) has at
most one solution by monotonicity and the incoming carry
\(2-\lfloor3(v+1)/p\rfloor\) works by the carry identity.

The matrix norm in maximum absolute row sum is at most
one. Let V be its first row and \(s=(1,-1,1)^t\).
Moving either of the two cuts by at most one digit gives
\(\|T(v)-sV\|_\infty\le4/B\). To bound \(|Vs|\),
write \(h=\lfloor B/12\rfloor,\ r=\lceil B/3\rceil\).
Pair digit j with \(j+h\) first for \(0\le j<h\)
and then for \(r-h\le j<r\). These are disjoint pairs
with equal signs in the first set and opposite signs
in the second. Their sum in absolute value is bounded
by \(h(|1+v^h|+|1-v^h|)\le2\sqrt2 h\). Therefore
\[
                  |Vs|\le1-(4-2\sqrt2)h/B<.91 .
\]
Any two successive matrices have product norm at most
\(.91+8/B<.92\). Pairing the L matrices, taking the
trace and restoring zero gives the bound. This pairing
argument and the treatment of the quadratic term below
were supplied by a prime-researcher.

## Distinct completions after a power

Set the selected j low groups to zero and let y be the
resulting representative in \(1,\ldots,p-1\). All fills
are \(y+u\) with \(u=\sum_{i\in J}u_i B^i,\ 0\le u_i<g\).
For distinct fills u and v we prove
\[
 \left|\mathbb E_y z(a(y+u)^e)z(a(y+v)^e)\right|<2^{-130}.
\]
The average is over all possible other input data,
including the high parts at the selected positions.

Let W be the indicator of the allowed representatives
normalized to mean one on the whole p-grid. A single
condition is the union of \(B/g\) intervals for
\(\{B^{L-1-i}y/p\}\). Use open endpoints and disallow
zero. The Fourier norm, meaning the sum of absolute
normalized coefficients, of each interval is at most
\(2+\log p<2^{29}\) by geometric summation. Each
rotation is a permutation of frequencies. The indicator
norm of one position is at most \(2^{69}\), and the
normalization factor is \(g^jp/(p-1)<2^{40j+1}\).
Consequently
\[
                 \|\widehat W\|_1<2^{109j+1}\le2^{14171}.
\]

Use the [Fejér approximation](gfn_carry_period.md#passing-to-each-large-coset-at-a-prime)
of each factor \(1-2[1/3<\{t\}<2/3]\) of z, with
depth \(D=2^{320}\), boundary radius \(\delta=2^{-160}\).
Write G for the resulting product on the grid.
Then \(|G|\le1\) and
\[
 \|\widehat G\|_1\le(1+(4/\pi)(1+\log D))^L<2^{41L/5}.
\]
For either polynomial \(P(y)=a(y+u)^e\), a nonzero
frequency in \(P(y)\) plus a linear twist has degree
e below p. The classical Weil bound for a nonconstant
polynomial of degree e prime to p gives normalized
absolute sum at most \((e-1)/\sqrt p\). Thus the
discrepancy of an interval of any rotation of \(P(y)\)
under W is at most
\[
 (2+\log p)\|\widehat W\|_1 e/\sqrt p < 2^{-300}.
\]
In particular the boundary error is controlled directly
on the conditioned input population. Using the bound
\(1/(D\delta)\) away from the two endpoints and two
inside, telescoping the factors gives
\[
 \mathbb E_y |G(P(y))-z(P(y))|
 \le E=L(9\cdot2^{-160}+2^{-290}).
\]
The same bound holds on a uniform grid with no powering.

Expand the two G factors in grid frequencies b and c
and W in frequency t. For terms where
\[
                    ab(y+u)^e+ac(y+v)^e+ty
\]
is nonconstant, the total absolute contribution is below
\(2^{14171+82L/5+3L-39L/2}<2^{-300}\).
For \(e\ge3\) the two highest coefficients force
\(b=c=0\) in every constant term, since \(u\ne v\)
and \(p\nmid e\). Then \(t=0\). The contribution is
\(\widehat G(0)^2\), bounded in absolute value by
\((E+\max_k|\widehat z(k)|)^2\).

### The linear resonance at the last square

At e equal to two one cannot discard every nonzero
pair. The terms with \(b+c=0\) give exactly
\[
  \mathbb E_y C_G(a(2(u-v)y+u^2-v^2)),\qquad
  C_G(s)=\mathbb E_{r\bmod p}G(r)G(r+s).
\]
Here y has weight W. Uniformly \(|C_G-C_z|\le2E\).
The affine argument permutes the grid. Cauchy-Schwarz
and Parseval give
\[
  |\mathbb E_y C_z(a(2(u-v)y+u^2-v^2))|
  \le\|W\|_2\left(\sum_b|\widehat z(b)|^4\right)^{1/2}
  \le 2^{14171}\max_b|\widehat z(b)|<2^{-300}.
\]
Thus in both cases all approximation and polynomial
errors together are at most \(4E+2\cdot2^{-300}<2^{-130}\).
In particular this argument covers the linear resonance
without assuming that it averages out on a digit interval.

## Adaptive queries

For a fixed set J of j positions, let \(m_J\) be the
conditional mean sign after revealing everything except
those low groups. Its second moment is the average of
the pair response over two independent fills. The
equal pairs contribute \(g^{-j}\), and the preceding
result bounds the rest by \(2^{-130}\) in absolute
value. This gives the fixed-set bound by Cauchy-Schwarz.

At a leaf of any query tree leaving at least m positions
unread, choose uniformly m of the unread positions,
then uniformly j of those. For each possible J, let
\(p_J\) be the probability, conditional on the leaf,
that this procedure chooses J. This vanishes if a
member was queried and is at most \(1/\binom mj\).
The leaf's predicted sign times \(p_J\) depends only
on the revealed data outside J. In fact changing a
group in J cannot alter the path before its first
query, and paths making such a query give zero.
The predictor's correlation with the true sign is
therefore at most
\[
  \sum_J\mathbb E[p_J|m_J|]
  \le\left(\sum_J\mathbb E[p_J m_J^2]\right)^{1/2}
  \le\left(\frac{\binom Lj}{\binom mj}
        (g^{-j}+2^{-130})\right)^{1/2}.
\]
Success above one half is half of this correlation.

## Finite checks and cost

The [replay](gfn_carry_precision.py) matched all 30
signed transfers, including 14 prime parameter rows.
It checked 1,530 fixed sets and 180 optimal decision
trees. Adaptive selection improved 33 of them. It
then checked 468 optimal trees with low groups and
free high parts. These improved over a fixed choice
172 times. All 846 subset bounds with actual second
moments held. The direct transfer, moment and decision
tree checks are finite identities. The physical margins
come from the analytic argument and rational arithmetic.
Multiplying the input by B makes the two forms proportional
and gave exact agreement in 162 comparisons. All 14
prime rows had a constant answer at exponent \(p-1\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_carry_precision.py
~~~

Three low-priority M4 runs took 2.60 CPU / 2.74 wall
seconds, peak RSS 49,610,752 bytes. No GPU, cloud
or target powers. No jobs are removed. Retain
[111,472.349 projected T4-years](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
for about 50% including proof and replay. Additional
saving **0%**, **1.0000×**. A remaining question is
how the bound changes when a truncation also keeps a
small exact checksum of the dropped digits.

### Checksum extension protocol

A checksum can convey the omitted bits even if they were
never queried. Test the case where for any omitted set the
partition of its fills by the checksum is fixed independently
of the visible data, up to relabeling. This includes the
whole input reduced modulo a fixed integer. Check the
adaptive bound with the number of nonempty checksum classes
divided by the number of fills in the diagonal term.
On the full-digit decision-tree panel through p=300, use
the word modulo 3, 5 and 8, and each possible positive
omission count through two. Challenge the bound with a
checksum that can depend arbitrarily on both visible and
missing data. Price a 64-bit additive checksum on the
physical grid with a quarter of the low nibbles hidden.

### A small exact remainder can accompany the truncation

Suppose the checksum partitions the \(H=g^j\) possible
fills of each fixed J into at most K nonempty classes
independently of y, up to renaming the classes. For
example \((x-1)\bmod K\) partitions u by \(u\bmod K\)
and then translates the labels by \(y-1\). More generally
a sum of functions of individual low groups plus a function
of the free high parts works in any finite abelian group.
The estimator gets the checksum before querying any digit.

For a class C of size h the conditional mean averages h
signs. Each distinct pair in that class still satisfies
the proved bound, since the class of fills is fixed
across y. The class probability is \(h/H\), so its
diagonal contribution to the second moment is \(1/H\).
Summing over the classes replaces \(1/H\) in the
boxed bound by \(\min(1,K/H)\). The adaptive argument
applies verbatim with the checksum included among the
outside data. In particular, two fills with the same
outside data and checksum induce the same decisions
up to the first query inside J.

For a 64-bit remainder, a quarter of the low nibbles
omitted adaptively and \(j=49\), the second moment
is at most \(2^{-132}+2^{-130}\). The advantage over
a coin is below **\(8.54\cdot10^{-6}\)**. Without the
fixed-partition property even one bit could be the answer
itself, giving success one and invalidating this conclusion.

On the small checksum panel 540 optimal trees passed
810 second-moment inequalities, with 265 perfect trees.
These small checks use the actual class moments, which
can be large. The additional run took 5.24 CPU / 5.32
wall seconds, peak RSS 57,475,072 bytes. No cost credit.
The next question is whether a useful partial calculation
of the last square can use data beyond exposed radix
groups and additive remainders, for example selected
coefficients of the uncarried product.
