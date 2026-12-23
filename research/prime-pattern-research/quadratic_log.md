# A single weighted divisor sum on the quadratic pool

## Protocol · 2026-12-18

Use the [25-bit mask and mixed six-query decoder](quadratic_band.md).
Write \(T^2=-58,\ y=2^{166096403}(3073+6i)\),
\(0\le i<2^{26}\), \(x=1+yT\), \(N=x\bar x\). Keep all known
exclusions masked. The goal is to compute one of the decoder's
weighted prime counts. Require an arithmetic evaluator with
all costs accounted for before assigning any improvement.
No fresh ranking holdouts or large primality tests.

1. Check the prime-researcher scalar proposal at \(p=20483\).
   Independently lift every root of \(N^{p-1}=1\bmod p^2\)
   and check \(p^3\) on the raw slope interval. Treat multiples
   of \(p\) using the existing sieve. Compare with the
   3-adic character where the normalized log can have
   valuation 17. For each character require a short exact
   formula and a second check by ordinary modular powers.
2. Try the agent's additive weight on the ideals of
   \(\mathbb Z[T]\) to obtain a unit at every label.
   Check both reduced forms, both signs, repetitions and
   the valuation modulo nine. Use the representation by
   \(d=g b^2+(58/g)c^2\), with \(g=1,29\). Compare
   a single pass over the forms against individual
   divisor evaluation and direct trial primality.
   Work with positive \(y=3j-1,\ 1\le j\le24\), so that
   \(y=-1\bmod3\), and with the original eight reduced
   labels at exponent 295 (same residue). Compare exact
   responses for all pre-existing in-capacity subsets,
   including the count-zero cases. Require exact agreement
   with all three weight alphabets of the mixed decoder.
3. Test the primitive ordered-triple correction from
   prime-researcher on every integer 2 through 4095 by
   direct coprimality counts, compare the ordinary triple
   and unitary pair tests, and try to prove whether the
   correction coefficients are forced. Include repeated
   prime factors with multiplicity at least three.
4. Bound the support of a literal universal form table
   even after sieving, using \(b=1,\ c=3j-1\) for
   \(j\le2^{83048195}\), squarefree \(d\) and both root
   orientations. Check a short analogue by explicit counting.
   Distinguish the number of terms with nonzero weight from
   those incident to the actual labels. Charge all setup,
   input generation, evaluation, proof and independent
   verification, using one low-priority CPU core.

### Further tests after the first form calculation

The agent found a smaller scalar prime \(p=9281\) by
searching sparse exponents. Independently lift all eligible
slopes including the zero class. Require an explicit
small divisor at every slope with valuation at least two.
Check the full scalar extractor at both primes and verify
the 3-adic scalar power formula at all four high-valuation
levels. Confirm the small form sums once more as scalar
Dirichlet convolutions by summing over all multiples without
forming a factorization of any candidate. Check the
multiplicity cases and compare direct three-coloring,
primitive triples and unitary pairs. Use tiny controls only.

### Stronger support test

The 25-bit argument counted the terms before testing label
incidence. Strengthen it even if every possible divisor with
a prime factor up through \(2^{262144}\) can be skipped for
free. Increase the inclusion-exclusion order to 255. For
large square factors use separation of solutions to
\(ap^2-58c^2=1\) and check the ratio identity on small
solutions. Require a unit on both orientations of each
retained norm. Compare the count of nonzero weights with
the maximum number of incidences over all unresolved labels.
This is an analytic bound with a hypothetical sieve.

## Scalar calculation

On the [13,332,059 survivors](quadratic_band.md) write
\(N_i=1+A s_i^2\), \(A=29\cdot2^{332192807}\),
\(s_i=3073+6i\). Every target is free of proper powers.
For a completely additive weight \(\ell\) on divisors of
\(n\), Möbius inversion gives
\[
 -\sum_{d\mid n}\mu(d)\ell(d)
 =\sum_{d\mid n}\mu(d)\ell(n/d)
 =\begin{cases}
 \ell(p)& n=p^e,\\
 0&\omega(n)>1.
 \end{cases}
\]
Indeed each prime's individual contribution cancels over
the subsets of all other primes. This is the logarithmic
derivative of the constant-one Dirichlet series sequence
with respect to the derivation \(f(n)\mapsto\ell(n)f(n)\).
[Earlier ternary version](dirichlet_lift.md)

Take \(p=9281\) and use
\(\ell(d)=\log_p(d^{p-1})/p\bmod p^3\) on units. Here
\(\log_p\) is the p-adic power series logarithm on
\(1+p\mathbb Z_p\). Its exact evaluation needs only
\[
 z=(d^{p-1}-1)/p\bmod p^3,\qquad
 \ell(d)=z-pz^2/2+p^2z^3/3\bmod p^3.
\]
Higher terms vanish because \(j-1-v_p(j)\ge3\) for
\(j\ge4\). The exponent \(p-1=2^{13}+2^{10}+2^6\)
takes 13 modular squarings and two additional multiplications.
The coefficient ring has modulus \(p^3=799437135041\)
and its inputs use \(p^4=7419576050315521\), respectively
40 and 53 bits with wider intermediate products. The
[arithmetic check](quadratic_log.py) also computes
\((d^{(p-1)p^2}-1)/p^3\bmod p^3\) by powering modulo
\(p^6\). All 510 checks with \(p=9281,20483\) agreed.

### Protecting the denominator

We need \(v_p(\ell(N_i))\le1\) everywhere on the current
mask. Labels with \(p\mid N_i\) were already removed.
For \(s_i=0\bmod p\) the valuation equals
\(2v_p(s_i)-1\) by the first term of the log. For each
other residue \(r\) with \(n=1+Ar^2\) a unit, the unique
lift \(s=r+pt\bmod p^2\) making the logarithm divisible
by \(p\) solves
\[
 2Ar\,t=(n^p-n)/p\bmod p.
\]
This follows because \(n^p\bmod p^2\) is the unique lift
of \(n\bmod p\) to a \((p-1)\)-st root of unity.
Intersect the lifts with \(3073\le s\le402656251\),
\(s=1\bmod6\). Check \(N(s)^{p-1}\bmod p^3\) on each.
The agent also solved by differentiating the Fermat quotient
and independently checked the roots via the lift modulo \(p^3\).

For \(p=20483\), 20,480 eligible nonzero residues gave
3,299 slopes to check, all passing. The 3,276 multiples
of \(p\) are smaller than \(p^2\) and have valuation one.
For \(p=9281\), 9,278 residues gave 7,242 lifts. There
are 7,231 multiple slopes. Across both cases at this smaller
prime, only two raw labels have valuation greater than one.

| Index | Slope | Verified divisor of the target |
| ---: | ---: | ---: |
| 14,355,648 | 86,136,961 | 101 |
| 33,824,631 | 202,950,859 | 61 |

These duplicate earlier exclusions. The normalized integer
character at three instead has valuation \(v_3(N_i+1)-1\).
Lifting the single allowed slope one ternary digit at a time
gave 5, 2, 1 and 0 labels with \(v_3(N_i+1)\ge16,17,18,19\).
The maximum occurs at index 16,048,647. The prime 9281
avoids carrying 17 spare ternary digits.

### One answer

Put \(e_i=v_p(\ell(N_i))\), \(u_i=\ell(N_i)/p^{e_i}\).
For an existing six-query weight \(w_i\) form
\[
 R=-\sum_i w_i p^{1-e_i}u_i^{-1}
             \sum_{d\mid N_i}\mu(d)\ell(d)\bmod p^3 .
\]
The needed inverse precision is at most \(p^2\) when
\(e_i=1\), since the inner sum is divisible by \(p\).
Each prime contributes \(p w_i\). Each composite contributes
zero. At up to six primes the unreduced weight sum is below
\(6\cdot13631489<p^2\), so ordinary division of the least
nonnegative \(R\) by \(p\) restores the original sum.
Reducing that integer modulo 13,631,489 gives the exact
mixed-radix response. This uses one Dirichlet convolution
and a weighted extraction, replacing the 26 convolutions
of the ordered count. The divisor sum still has to be
generated.

## A unit on the quadratic ring

The agent's alternative is defined at every raw label.
Take \(T^2=-58\), \(x=1+yT\) and
\[
 F(z)=\operatorname{Re}\left((1-T)\frac{\log_3(z^8)}3\right)
 \bmod 3^{17}.
\]
The residue ring modulo three is the field with nine
elements, so \(z^8=1\bmod3\) at every unit.
This gives an additive character of multiplication
and \(F(-z)=F(z)\). At \(y=2,5,8\bmod9\) the coordinates
of \((x^8-1)/3\bmod3\) are respectively \((0,2),(2,0),(1,1)\).
In every case \(F(x)=2\bmod3\). The original slopes satisfy
\(y=-1\bmod3\). Thus there is always an inverse. For the
conjugate, the three values of \(F(\bar x)\bmod3\) are
1, 2 and 0, so the sign cannot be discarded.

Only \(z\bmod3^{18}\) is needed. Set \(v=(z^8-1)/3\) and
evaluate the polynomial with terms
\((-3)^{j-1}v^j/j\) through \(j=20\), cancelling powers of
three before division. For \(j\ge21\), \(j-1-v_3(j)\ge17\)
by direct checking through 23 and the logarithmic bound
thereafter. The code also takes \(z^{8\cdot3^{16}}\bmod3^{34}\),
subtracts one and divides by \(3^{17}\) before projecting.
All 544 small ring controls agreed.

For \(d\mid N\) set \(\mathfrak a_d=(d,x)\). At every
rational prime dividing \(N\), exactly one of the two
conjugate prime ideals divides \(x\). Such a prime splits
since \(-58\) has the square root \(y^{-1}\) up to sign
and \(N\) is prime to 58. A common rational factor of
the two coordinates of \(x\) would have to divide one.
Thus these ideals have norm \(d\) and multiply according
to divisor multiplication whenever the product divides \(N\).

The two reduced forms of discriminant \(-232\) give a
generator \(z_d\) of \(\mathfrak a_d^2\), unique up to sign.
Concretely for
\[
 d=g b^2+(58/g)c^2,\qquad g\in\{1,29\},\quad
 gby=\pm c\bmod d,
\]
use \(z_d=(gb\pm cT)^2/g\). The primitive vector
\(gb\pm cT\) belongs to \(\mathfrak a_d\) and has norm
\(gd\). Its extra ideal factor for \(g=29\) is the
ramified ideal above 29, whose square is \((29)\).
[Divisor and form bijection](<../experiments/short-transform-332268407/race/common-power/folded-lucas/proth_diffusion_fareypool.md>)

Consequently \(F_d=F(z_d)/2\) is completely additive
on these divisors and \(F_N=F(x)\). A row of the form
table supplies \(F_d\) from \(g,b,c\) and the matching
sign. For each signed row compute its label progression
and sum the precomputed \(w_i/F(x_i)\) there. Multiply
by \(-\mu(d)F_d\). The total modulo \(3^{17}=129140163\)
gives the exact weight sum at up to six hits. The
orientation depends on the matched root. The scalar
construction uses the same coefficient for every label
divisible by \(d\).

### Direct small aggregates

For 24 slopes \(y=3j-1\) in two blocks, the joint
form implementation processed 23,410 primitive squarefree
rows with 46 oriented incidences. It generated the Möbius
table by sieving, checked the signed generators by separate
lattice reduction, and returned 19,698,574 and 15,344,000.
The ordinary scalar convolution checked 2,174,687 multiples
and gave the same two sums. Trial primality confirmed 13
primes across the two blocks. Exact integer comparison
confirmed that both actual sums fit the output rings.
The six-hit bound concerns the worst-case weight sum,
independently of these small examples.

At exponent 295, FLINT checked the eight earlier inputs'
prime labels or both factors. The divisor identities
recovered all eight bits by the two scalar primes and by
the ideal character. Three weight alphabets on all 255
nonempty subsets gave 765 matching projected sums.
Known factors are used only in these diagnostic controls.
The direct small aggregate loops use no supplied labels.

## Removing most Möbius indices for one ternary digit

A different identity from the prime-researcher review
counts primitive triples
\[
 C(n)=\#\{abc=n:\gcd(a,b,c)=1\}
     =\sum_{d^3\mid n}\mu(d)\tau_3(n/d^3)
     =3^{\omega(n)}\prod_{p^e\parallel n} e.
\]
A local triple of exponents summing to \(e>0\) has at
least one zero in \(\binom{e+2}2-\binom{e-1}2=3e\)
ways, taking the second count as zero when \(e<3\).
Thus \(C(n)/3\bmod3\) gives the prime bit on this pool.
Only cube divisors need Möbius weights. It is also
possible to replace three by any prime \(r\). Each
nonzero local exponent assignment with minimum zero
has a free cyclic orbit of size \(r\), and exponent one
contributes exactly \(r\). This gives the normalized
indicator modulo \(r\) without a multiplicity bound.

The correction is forced within this type of universal
rule. Suppose one uses coefficients \(c(d)\) instead of
\(\mu(d)\) with ordered \(r\)-tuples and \(d^r\mid n\).
Take \(n=p m^r\) for a fresh prime \(p\). After division
by \(r\), the term indexed by \(d\mid m\) contains
\(\tau_r((m/d)^r)=1\bmod r\) by cyclic rotation.
Hence \(\sum_{d\mid m} c(d)=[m=1]\bmod r\), forcing
\(c=\mu\bmod r\) by inversion. Even in any fixed reduced
progression one can choose \(p\) in the required class
when \(m\) is coprime to its modulus. This last step
uses Dirichlet's theorem on the unbounded progression.
It supplies no such witnesses inside the finite pool.

All 4,094 literal triple counts and both formulas agreed.
For 1,339 nonpowers coprime to six the corrected trit
matched both primality and the parity of unordered
unitary factor pairs. The uncorrected trit failed on ten,
starting at \(875=5^3\cdot7\). At 127 odd inputs through
255, the earlier count of roots of \(x^3=x\) was
\(3^{\omega(n)}\) as expected. The cube correction
provides a different route to this decision and leaves
the cost of \(\tau_3\) extraction open.

## Support before testing the labels

### One row of the norm forms

Write \(L=2^K\), \(c=3j-1\), \(1\le j\le L\),
\(3\nmid j\), \(d=1+58c^2\). At both signs, the
oriented log is a unit by the modulo-nine check. Use
\(K=83048195\) below every square root, or \(K=166096395\)
below every candidate. Indeed \(d<2^{2K+10}\).
Even granting a free filter for all prime divisors through
\(B=2^{262144}\), there are more than \(2^{K-74}\)
squarefree remaining norms in this row.

For the small primes let \(\rho(p)\) count forbidden
residues of \(j\). All are zero at \(p<31\).
For \(p\ge31\) there are at most two. The number
of primes in \((2^m,2^{m+1}]\) is at most
\(2^{m+1}/m\) by the central binomial coefficient.
Consequently
\[
 s=\sum_{p\le B}\rho(p)/p
 \le 4\sum_{m=4}^{262143}1/m
 \le 1+4\log(262144/4)<46.
\]
Use inclusion and exclusion to odd order 255, separately
on \(j=1,2\bmod3\). The complete density product is at
least \(\exp(-31s/29)>2^{-73}\). The first omitted
symmetric sum is at most \(46^{256}/256!<2^{-260}\).
The CRT rounding errors over both progressions total
less than \(2^{66846977}\) by bounding each order \(r\)
by \(2(2B)^r\).

The larger primes through \(L^{3/4}\) remove at most
\(2L/B+2L^{3/4}\) by their square divisibility tests.
Beyond this cutoff write \(ap^2-58c^2=1\), with
\(a<1024\sqrt L\). For a fixed \(a\), the positive
numbers \(ap+c\sqrt{58a}\) have norm \(a\).
The ratio of the larger to the smaller of two of them is
\[
 (ap_1p_2-58c_1c_2)+(p_1c_2-p_2c_1)\sqrt{58a}.
\]
It has norm one and integer half-trace at least two.
Thus the ratio exceeds two. When \(58a\) is square,
the positive integer ratio and conjugate must both be one
and there is no such pair. Each number is less than
\(2\sqrt{ad}\), allowing fewer than \(2K+12\) solutions
per \(a\). All losses leave more than \(2^{K-74}\)
squarefree norms with both oriented weights nonzero.
The controls include 96 quotient identities.

For just the actual cutoff \(2^{25}\), truncating after
63 and bounding the large-square tail by
\(2L/2^{25}+2\pi(32L)\) already gives over
\(2^{83048182}\) at the smaller \(K\).
The bound \(\pi(32L)\le\sqrt{32L}+128L/(K+5)\)
follows by applying the dyadic primorial bound
\(\log_2\prod_{p\le32L}p\le64L\) above \(\sqrt{32L}\).
Among 1,024 small \(j\) with trial cutoff 64, 811
norms were squarefree with the positive orientation a
unit, 537 of these had both orientations units.

### Extending the check to two coordinates

The independent review proposed letting both coordinates
vary to get a bound on the whole table. Before using this
refinement, verify the local forbidden counts for primes
31 through 97 and the injection from primitive representations
to roots, including repeated factors in the representation
bound. Check all positive \(b,c\le64\) with \(b\) prime to
58, and count the unique incidences they permit for each norm.

Put \(A_0=9\prod_{p\le29,\ p\ne3}p=19409079690<2^{35}\).
Take \(1\le b,c\le L\) with \(b=1,\ c=2\bmod A_0\).
Then \(d=b^2+58c^2\) is \(233\bmod A_0\), prime to all
primes through 29. Both orientations give units by the
previous computation. For each prime \(p>29\) there are
at most \(2p\) forbidden residue pairs. When \(b\ne0\bmod p\)
there are either zero or two solutions for \(c\), and
when \(p\mid b\) the only solution is \(c=0\bmod p\).
The same \(s<46\) and order 255 therefore apply to
the local densities in this rectangle.

For a squarefree product \(m\) of \(r\) sieving primes
there are at most \(2^r m\) forbidden pairs in the CRT
intersection. Each such pair contributes a box count
differing from \(L^2/(A_0m)^2\) by at most
\(2L/(A_0m)+1\). Summing these errors over all products
costs less than \(2^{K+66846980}\), since \(m\le B^{255}<L\)
and there are at most \(B^r\) products of length \(r\).
The density main term before the larger squares is at
least \((2^{-73}-2^{-260})L^2/A_0^2\).

For \(B<p\le L^{3/4}\) at most \(3L^2/p^2+2L\)
pairs have \(p^2\mid d\). If \(p\mid b\) it must also
divide \(c\). Otherwise each \(b\) gives at most two
simple lifts modulo \(p^2\). The sum is at most
\(3L^2/B+2L^{7/4}\). For larger squares write
\(d=ap^2\), \(a\le59\sqrt L,\ p<8L\). The number of
positive representations with \(b\) prime to 58 is
at most \(\tau(d)\). Indeed strip \(h=\gcd(b,c)\).
For each \(h^2\mid d\) the primitive pairs inject into
the roots of \(1+58r^2\bmod d/h^2\) via \(r=c'/b'\).
The determinant of two pairs with the same root is
divisible by \(d/h^2\) and smaller in absolute value,
so the primitive pairs coincide. The sum of the root
count bounds \(2^{\omega(d/h^2)}\) is \(\tau(d)\)
by multiplying the local identity
\(\sum_{j=0}^{\lfloor e/2\rfloor}2^{[e>2j]}=e+1\).
Now \(\tau(ap^2)\le3\tau(a)\le6\sqrt a\), giving
less than \(2^{15}L^{7/4}\) further losses.

Thus more than **\(2^{2K-180}\)** positive pairs remain
squarefree and free of primes through \(B\), already
with \(g=1\). Each has both oriented log weights nonzero.
Distinct pairs at the same norm cannot give the same
signed root, by the determinant argument including opposite
signs. Tests verified the local counts at 15 primes,
1,984 representations on 1,958 norms and 3,220 distinct
signed primitive roots.

### How many rows can hit a label?

For each surviving \(N_i\), at most
\(2^{\lfloor332192870/b_0\rfloor}\) squarefree divisors
can be composed of primes above \(2^{b_0}\). Each gives
one matched signed row, by the form bijection. There are
fewer than \(2^{24}\) surviving labels. Divide this upper
bound on the total number of incident rows by the rectangle
lower bound. It applies to uniform sampling from the entire
table of nonzero rows with the indicated cutoff, **before**
testing any label congruences. The rectangle alone already
fits below the indicated size.

| Range | Trial cutoff bits | Fraction of rows hitting any survivor below |
| --- | ---: | ---: |
| Through the smallest square root | 25 | \(2^{-152808472}\) |
| Through the smallest square root | 262,144 | \(2^{-166094919}\) |
| Through the smallest candidate | 25 | \(2^{-318904872}\) |
| Through the smallest candidate | 262,144 | \(2^{-332191319}\) |

The larger cutoff is hypothetical and serves only to
bound the effect of even a very strong free filter. At
that cutoff a row can hit at most one label. A common
prime would divide \(s_i^2-s_j^2\), whose nonzero linear
factors are both less than \(2^{30}\) in magnitude.
The table count does not constrain implicit summation
or a generator that starts from matched incidences.
For a sampler with point masses at most \(C\) times
uniform, multiply the displayed bounds by \(C\).
The same bound applies at each adaptive step conditional
on the full preceding history if this pointwise limit
continues to hold.

## Price and reproduction

The six-response plan would retain its **58.75%**
conditional lower estimate under the previous two
prime-count assumptions. It needs every weighted
extraction, generation of Möbius and logarithm weights,
sieve setup beyond the reserve, rank recovery, retries
and all other selection work in 26,935,000 T4 seconds
or 2.019712 seconds per term on average. The 365-day
account also reserves 1,000 seconds for setup and two
2,300,000-second Proth paths for proof and independent
replay. The universal table and small direct calculations
supply no timing credit. The direct estimate remains
**376,890.98 T4-years** at 50% under the fixed mean
1.78825 and equal independent rates.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_log.py
~~~

Apple M4, one low-priority CPU core. On the last run
the direct form sum including its control checks cost
0.060855 CPU seconds and the scalar method with the
Möbius table already supplied cost 0.091637. Trial
primality on the same 24 small labels took 0.000140.
These are small implementation timings. The complete
final run took 0.83 wall seconds and 0.81 CPU seconds.
All five primary runs together took 3.90 wall and
3.69 CPU seconds, peak 63,930,368 resident bytes,
plus development and independent checks. No GPU, Colab,
fresh holdouts or prize-size primality tests.
