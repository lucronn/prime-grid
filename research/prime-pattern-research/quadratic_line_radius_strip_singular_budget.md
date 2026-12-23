# Random complete quadratic rows with an exact digit floor

## Protocol · 2026-12-19

A singular offset can be much larger than the minimum
one needed by the [cubic trace](quadratic_line_radius_strip_third.md).
Test a new distribution that uses neither a special
auxiliary prime nor a cut inside a complete sum. Select
an entire row by a random center, with the **last**
positive label uniform on a long progression. Make
every label pass the sieve and support the same proof.
Use the actual digit floor and cap the width overhead.

* Take \(X=3^{209590328}\), \(n=2^{18}\), \(Y=2^{19}\),
  \(H=7\cdot3^b\), \(B=3H^2\). Choose the least \(b\)
  for which \(8nB\ge X\). Use centers in
  \(B(2n-1)^2+(X/2,X)\) with a single CRT prescription.
  Require exactly \(n\) positive odd parameters, every
  surviving label in the proof class, and no prime
  through \(Y\) dividing any label. Check whether the
  result is still possible at \(b-1\).
* Assume Dirichlet GRH as in the [fixed progression
  analysis](quadratic_line_radius_strip_grh.md).
  Bound the mean, ordered pair and triple counts on
  each whole row. Use a Selberg level derived from
  the center progression length, with the actual
  differences of the odd squares. Account separately
  for all composite marks and random bit truncation.
  Find the least number of independent complete rows
  giving a certified half chance in this model. Price
  both adaptive signed bisection and nonadaptive large
  queries for localization after the first odd bit.
  Compare with stopping one row earlier. Charge the
  new deterministic proof and independent replay.
* At small heights use the same least-power rule and
  every applicable center in a bounded progression.
  Verify the last parameter, every label, trace, sieve
  and both decoders independently. Test the signed and
  triangular permutations on every index of small
  dyadic groups. Enumerate all bit patterns through
  length eight. Include an odd group with multiple
  positives that defeats a single-index decoder.
  No fitting, production powers, GPU or cloud.

The initial model cleared one half. Before testing a pure
power of three, remove the factor seven from \(H\) and
set \(A=3\bmod7\). Include both ordinary complete rows
and rows with \(43^9\parallel A,\ 43\nmid t\). Test the
same \(n,Y\), every step of the winning decoder and a
uniform debit for possible marked multiples of seven.
Use a bounded number of independent draws, compare 62
and 63, and include the extra cost of evaluating the
two rows of a 43 comparison. Check the extension of
the trace to all three usable residues at seven.
Independently refine the baseline wheel constant by
integer rounding of the finite product.

## Conditional result and the missing operation

Under Dirichlet GRH, at most **50 whole-row answers
and 18 balanced answers** give a probability greater
than **.50019821** of returning a prime in the size
and certificate class. Each whole row has 262,144
labels and each balanced answer uses 131,072. This
counts *exact* parity answers. A method to compute
them in the budget below is missing. No measured
enrichment, accelerator saving or discovery follows.

Write \(\Delta_j(q)=\sum_{t>0,\ {\rm odd}}q^{jt^2}\)
over the binary field. The [marker](quadratic_line_radius_strip_other_forms.md)
at positive \(N=13\bmod24\) is
\(f(N)=\tau(N)/2\bmod2=[q^N]\Delta_1^5\).
For \(T_i=i(i+1)/2\) the needed bits are
\[
 \begin{split}
 R(A)&=[q^A]\Delta_1^5\Delta_B,\\
 L_j(A)&=[q^A]\Delta_1^5 q^B
    \sum_{i\ge0}\binom{T_i}{2^j}q^{8BT_i},
                  \qquad 0\le j<18 .
 \end{split}
\]
Equivalently the last 18 bits are the coefficients at
\(w^{2^j}\) after replacing \(q^{8B}\) in the triangular
series by \((1+w)q^{8B}\). The coefficient notation
defines a target operation. Expanding the series to
degree \(A\) is infeasible.

### Complete support and the wheel

Use
\[
 \begin{gathered}
 X=3^{209590328},\quad a=69863447,\quad D=3^a,\quad
 n=2^{18},\quad Y=2^{19},\quad P=\prod_{5\le q\le Y}q,\\
 b=104795156,\quad H=7\cdot3^b,\quad B=3H^2,\quad
 m=16DP,
 \end{gathered}
\]
where the product is over primes. Choose **one** class
of centers \(A\bmod m\) by CRT. Require \(A=8\bmod16\),
\(A=1\bmod D\), \(A=2\bmod7\), and at each other
\(q\mid P\) choose the least residue with \(3A\)
nonsquare modulo \(q\). Sample uniformly with replacement
from this class in the open interval
\[
                   B(2n-1)^2+(X/2,X).
\]
In particular the center itself can have prescribed
divisors. Prime counts are always taken on the translated
**unit** classes of the labels.

At \(t=2i+1,\ 0\le i<n\), all \(N_i=A-Bt^2\) satisfy
\(N_i=1\bmod D,\ N_i=2\bmod7,\ N_i=5\bmod8\).
A divisibility \(q\mid N_i\) at any other wheel prime
would make \(3A\) a square. The last label exceeds
\(X/2>10^{99999999}\). The jump to the next odd square
is \(8nB>7.16X\), so the next label is negative.
One less power of three gives jump below \(.796X\)
and can include an extra term at this sampling width.
The maximum center satisfies
\[
             A<938677X<3^{13}X=D^3<2^{332192831}.
\]
Thus all labels have from 100,000,000 to 100,000,007
decimal digits and admit the [trace and centered
gap test](quadratic_line_radius_strip_third.md). The cutoff is
in the definition of a positive term of the series.
There is no incomplete lower tail to subtract.

As a variant, replace the nonsquare prescription at
43 by \(A=43^9\bmod43^{10}\), multiply \(m\) by \(43^9\)
and omit \(43\mid t\). This leaves 256,048 positions.
The unweighted screen equals \(R(A)\oplus R(A/43^2)\)
since \(f(43^2M)=f(M)\). For weighted bits use the
original parameter \(43t\) in the lower weight.
The main result uses the unscreened construction
with a nonsquare at 43.

## Finite probability bounds

Write \(J\) for the number of eligible centers,
\(V=\varphi(m)/m\), \(U=332192831,\ L=332192809\),
\(x=1/(VU\log2),\ \epsilon=2^{-120}\). For either
modulus the [rational checks](quadratic_line_radius_strip_singular_budget.py)
use the bin counts through \(Y\), yielding 43,388 primes
in \(P\), \(\log_2 P<774905,\ \log_2m<111505902\),
and \(2^{220686900}<J<2^{222000000}\).
The last label alone gives \(J\) distinct candidates.
The [finite product inequality](quadratic_line_radius_strip_square_budget.md)
at this \(Y\) gives \(1/V<24\) and
\[
 \frac{1.781\cdot19}{U}\left(1-\frac1{2\log^2Y}\right)
 <x<
 \frac{1.782\cdot19}{U}\left(1+\frac1{2\log^2Y}\right).
\]

### Individual and joint probabilities

For any retained position the endpoints are fixed
translates of \(X/2,X\), separated by \(X/2\). The
[explicit cyclotomic inequality](quadratic_line_radius_strip_grh.md)
under Dirichlet GRH gives error below \(\sqrt y\log y\)
at either endpoint \(y\), using \(\log m<\log y\).
An upper endpoint is a multiple of three, and the
lower is half-integral. Dividing the combined error
by \(J\) costs less than \(2^{166096416+29}/J\).
Including rounding of \(J\), the marginal probability
is between \((1-\epsilon)x\) and
\((1+\epsilon)xU/L\). The proof needs no independence
of different positions.

For \(i<j\), the gap is \(4B(j-i)(j+i+1)\).
Both small factors are strictly below \(Y\) and
\(B\) is smooth through seven. Thus at every
prime above \(Y\), distinct positions exclude distinct
center indices. Use the [Selberg majorant](quadratic_line_radius_strip_dense.md)
with \(z=2^{110343000}\). For \(h=2,3\) specified
positions the joint probability is at most
\[
         c_h=h!\left(\frac{xU}{110343000}\right)^h+\epsilon .
\]
Indeed group \(\sum_{r_1\cdots r_h\le z}1/(r_1\cdots r_h)\)
by the radical above \(Y\). At an active prime the local
factor \((1-1/q)^{-h}-1\le h/(q-h)\), by Bernoulli's
inequality. Successive integration gives at least
\(\log^h z/h!\) in the harmonic sum. Small primes
cost \(V^{-h}\). The incomplete-period error is at
most \(z^2(1+\log z)^{2h-2}/J<\epsilon\), using
\(h^{\omega(d)}\le\tau_h(d)\) on squarefree support
and summing the ordered divisor tuples.

For \(s\) retained positions let \(K\) count primes.
A lower bound on \(\mathbb E[K-K(K-1)]\) is
\[
              g=s(1-\epsilon)x-s(s-1)c_2 .
\]
Use the minimum at the **two endpoints of the same
variable** \(x\), by concavity. The unscreened
\(g>.013775187305037\). Charging unrelated endpoints
in the two terms gives only .49603636 before false
marks at 50 rows. For comparison
\(\Pr(K\ge3)\le s(s-1)(s-2)c_3/6<.000525\).
The argument below already handles such rows inside
the second-moment inequality.

An independent full sieve with directed integer
rounding of \(\prod_{q\le Y}q/(q-1)\) on a \(2^{80}\)
grid gives numerator bounds
28360539890937716947481438 and 28360539890937716947529227.
The replay reproduces both, giving \(g>.01377789167\).
The table retains the more conservative analytic
product bounds.

### Decoding at full query width

Probe independent centers until the first odd answer
or the cap. If a row has one prime and no false marks,
the 18 answers \(L_j\) return exactly \(T_i\bmod n\)
for its index, by the binary binomial identity. These
triangular residues permute \(0,\ldots,n-1\). For
different indices the factors of
\(2(T_i-T_j)=(i-j)(i+j+1)\) have opposite parities,
and neither is zero modulo \(2n\). This proves the
permutation and the exact half width of each bit.
Inverting by a table of \(n\) small integers is enough.
The whole row and all bit masks are fixed before
evaluating the first answer.

An alternative adaptive decoder uses the signed odd
representative \((-1)^i(2i+1)=1\bmod4\). Subtract one
and divide by four to obtain a consecutive interval
of integers in alternating order. Select one child
modulo \(2^{j+1}\) of the current odd class modulo
\(2^j\) at each step. Every query is a single
bilateral residue class. This decoder always locates
a mark on an odd row, but its last query has one
position. The balanced decoder avoids that requirement.

For a rigorous bound on the balanced version, first
work with the true prime bits. Write \(s_1=\Pr(K=1)\)
and \(h=\Pr(K\ge3\text{ odd})\). Pointwise,
\[
 [K=1]\ \ge\ K-K(K-1)+3[K\ge3\text{ odd}].
\]
Hence \(s_1\ge g+3h\). Count every first odd row
with multiple primes as a failure, including cases
where decoding would actually work. With \(r\) rows
remaining, the recurrence for the lower success
probability is \(F_{r+1}=s_1+(1-s_1-h)F_r\).
At a lower bound \(v\le3/4\) this is at least
\[
          g+(1-g)v+h(3-4v)\ \ge\ g+(1-g)v .
\]
Consequently \(1-(1-g)^r\) suffices through the
planned cap. The cancellation here is essential for
a decoder that may fail on several marks.

### False marks and random bits

A composite mark has the form \(q f^2\) with \(q\)
prime, \(f>Y\), \((f,m)=1\). Each position is uniform
on a progression of \(J\) labels. For \(f\le2^{60}\)
use the [small-square count](quadratic_line_radius_strip_dense.md)
by interval Brun–Titchmarsh, with \(q\) in a single
unit class modulo \(m\) and at most \(J/f^2+1\)
successive positions. There are 48 possible unit
classes of \(f\bmod210\). For larger \(f\) sum
\(1/f^2+1/J\) through \(\sqrt{2^U}\).
The total probability per position is bounded by
\[
 \frac{48(1+\epsilon)}{(220686900-120)\log2}
        \cdot48\left(\frac1{Y^2}+\frac1{210Y}\right)
        +2^{-60}+\epsilon .
\]
Take 222,000,128 independent bits per center. Reject
on the incomplete final multiple of \(J\), with
probability below \(2^{-128}\). A union bound on every
planned row, including all reuse during decoding, gives

| Positions per row | Rows | Before debit | After debit |
| ---: | ---: | ---: | ---: |
| 262,144 | 49 | .493219006776 | .493217248835 |
| 262,144 | 50 | .500200009880 | **.500198216063** |
| 256,048 | 50 | .499479021758 | .499477269656 |
| 256,048 | 51 | .506359560399 | **.506357773254** |

The entries are lower bounds rounded down. Even maximizing
the quadratic over the rate gives
\(g\le s(110343000/U)^2/(8(s-1))\), insufficient for
49 rows. This concerns the stated certificate. The
independent product calculation gives a slightly better
50-row bound above .5002667.

## A pure power of three, including the 43 comparison

To use the [singular series](quadratic_line_radius_strip_singular_hecke.md)
directly, take \(H=3^{104795157}\) and \(A=3\bmod7\).
The new jump ratio is between one and two. The same
width caps apply. Now \(H^2=1\bmod7\), so each label
is \(0,3,4,5\bmod7\). Positions divisible by seven
are composite. Keep them in the answer and charge
any false marks. At the other three residues the
[seventh-root proof](quadratic_line_radius_strip_cubic_proof.md)
still works. Multiplication of seventh-root indices
modulo signs acts by either of the two nontrivial
three-cycles. The powered element at a prime is
therefore \(\omega\) or \(\omega^2\), with the same
necessary trace \(-1\). The converse and centered gap
are unchanged. The [two trace paths](quadratic_line_radius_strip_third.py)
now initialize \(\mp13/7\) by selecting the exact
small quotient from \(N\bmod7\).

The first and second moments count only unit positions.
For a mark \(q f^2\) at a multiple of seven, \(q\ne7\)
since \(N=13\bmod24\). At \(1<f\le Y\) one must have
\(f=7^j,\ 1\le j\le6\). For each \(j\) the prime is
in one class modulo \(m/7\) with interval width divided
by \(49^j\). The same GRH estimate, with log lower
bound \((L-38)\log2\) and \(\varphi(m)=6\varphi(m/7)\),
gives at most \(6xU/((L-38)49^j)+\epsilon\) per
position. Summing the geometric series costs at most
\(xU/(8(L-38))+6\epsilon\) per seven position.

For every position and \(Y<f\le2^{60}\) use the
looser bound \(288(1+\epsilon)/(Y(220686900-120)\log2)\),
allowing the factor six and summing over all integers.
The large tail is at most \(7/2^{60}+\epsilon\), since
the center modulus shares at most a factor seven with
\(f^2\). Let \(c\) be this total row debit including
random rejection. Coupling each row to the ideal prime
experiment loses at most \(c\) in the recurrence for
that row. Thus \(v_{r+1}=g-c+(1-g)v_r,\ v_0=0\)
suffices, giving
\((1-c/g)(1-(1-g)^r)\).

| Pure power | Unit positions | Seven positions | \(g\) floor | \(c\) cap | 62 rows | 63 rows |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ordinary | 187,245 | 74,899 | .01246211 | .00095794 | .49890631 | **.50419306** |
| Exclude 43 | 182,890 | 73,158 | .01232121 | .00093567 | .49563518 | **.50091390** |

In particular a claim that the complete screened bit
always vanishes on the second distribution contradicts
the moment calculation under Dirichlet GRH. Here the
required proof precision is much smaller than \(H^2\).
These bounds do not settle vanishing on the more
restrictive centers \(A=1\bmod H^2\).

## Compute threshold and controls

The basic plan samples up to 13,107,200 positions using
1,387,500,800 random bytes. Including 18 half-row
scans gives 15,466,496 visits. In the paired pure case
charge all 6,096 multiples of 43 on every lower scan.
The proof has bit caps
221,461,886 for \(K\) and 332,192,828 for \((N-1)/12\).
Use the [two trace paths and counts](quadratic_line_radius_strip_third.md),
6.6899224 ms per full square with fused linear operations
and the indicated product-to-square ratio. Allow 1 ms
per planned position and 75 days for the sieve, CRT,
randomness, setup, decoding, gaps, output, verification
overhead and retries. This timing and the capacity of
the reserve remain assumptions. The seconds below are
the maximum equal allowance after both proof paths.
For the screened pure case charge both full coefficients
per answer. Each capped plan must finish strictly inside
the year.

| Ratio | Proof and replay days | Basic, 68 | Pure, 81 | Pure paired, 162 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 90.2289 | 253,599 | 212,856 | 106,425 |
| 1.5 | 99.2623 | 242,121 | 203,220 | 101,607 |
| 2 | 101.9671 | 238,684 | 200,335 | 100,164 |

The independently sampled marginal comparison needs
6,781,164–6,824,204 tests, or 838,160–944,619 T4-years,
under the same timing model. That comparison applies
to this family alone. The [earlier direct model](quadratic_line_deep.md)
is cheaper. Even a 68-answer plan must compute the
full and weighted parities together in under roughly
16.23–17.25 million seconds on one T4. The price of
those evaluations remains open.

The [replay](quadratic_line_radius_strip_singular_budget.py)
used heights and widths \((6,4),(7,4),(8,8),(9,8),(15,16)\)
with \(X=3^{3h-1},Y=2n\), minimal \(b\) for the jump
and minimal \(a\) covering the highest center. Every
center in the selected class was used in both constructions.

| Family | Centers | Labels | Primes | Extra marks | Odd rows | Balanced misses on odd rows |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| With seven in \(H\) | 846 | 4,828 | 864 | 31 | 373 | 53 |
| Pure | 1,797 | 8,648 | 1,222 | 117 | 767 | 46 |

The misses count a decoded zero bit. Seventy-one of
the extra marks in the pure family were divisible by
seven. All screened trace verdicts agreed with FLINT.
All 276 patterns through dyadic width eight were checked.
Of 138 odd patterns, the balanced decoder missed 68.
The adaptive signed decoder found a mark on every odd
pattern. Both permutations held through width 1,024.
The high small-case multiplicities test the failure
modes and supply no target prime-rate calibration.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_budget.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_third.py
~~~

The bin estimate, four budget runs, independent wheel
audit, prior trace regression and repeated-visit pricing
used .07, .17, .46, .29, .94, .06, .48 and .10 M4 CPU
seconds. Total 2.57 CPU seconds and 2.80 summed
elapsed seconds, peak RSS
33,226,752 bytes. An initial sensitivity assertion
mistakenly applied the 50-row comparison to 51 rows.
The first pure replay also hit a toy cap of 1,000
centers, removed to run the full census. The prior
10,676 ordinary inputs and 1,921 planted composite
cases still pass. No target powers, GPU or cloud runs.


