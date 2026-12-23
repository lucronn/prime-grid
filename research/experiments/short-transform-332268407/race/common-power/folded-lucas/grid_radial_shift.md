# One exact divisor series on the original 62 rows

The complementary scale \(d=W/a\) transfers every surviving candidate
to an offset from one common center per row. A single principal
character works for all **9,975,704 survivors** of the [saved walk](grid_radial_walk.md).
The coefficient is exactly the candidate's divisor count. Two bits
per coefficient suffice with saturating arithmetic. Truncating the
series gives a one-bit test for compositeness instead.

The [replay](grid_radial_shift.py) checked the required coprimality at
every saved position. On 170 small positions both exact versions
identified all 72 primes. Reducing the original counts modulo four
marked 76 positions. The actual large coefficients remain unevaluated.

The width and height both matter. With the original 35-bit cap on
scales, a single row designed for a 50% chance of containing a prime
requires an interval wider than \(2^{74.69}\) in the scaling model below.
Even writing one bit per position at 320 GB/s takes **over 377 years**.
The calculation leaves room for a sparse method that avoids a full scan.

## Principal character and exact flags

Use \(X=2^{332192810}\), \(H=2^{44}X\) and
\(W=\operatorname{lcm}(1,\ldots,70)=79211881234889091923261227200\).
For one [original multiplier](grid_radial_seed.md) k define
\[
 T=2qkW,\qquad n_a=1+2qka,\qquad d=W/a,\qquad T+d=dn_a .
\]
Every prime dividing d is at most 67. The screen gives
\((W,n_a)=1\). Let \(\chi_0(c)=[(c,W)=1]\). Then
\[
 [z^{T+d}]\sum_{c\ge1}\chi_0(c)\frac{z^c}{1-z^c}
     =\sum_{c\mid dn_a}\chi_0(c)=\tau(n_a).
\]
The counts include just the divisors of \(n_a\), since removing all
prime powers supported on W from \(dn_a\) leaves \(n_a\). A prime
gives exactly two, and any composite gives at least three. In a direct
nonnegative accumulation one can replace every count by its minimum
with three after every addition. This preserves the test for equality
to two. [Earlier saturation example](grid_circle_score.md#saturation-and-ordinary-residues)

For a Boolean flag take \(C=2^{166096427}=\sqrt H<X\). The test becomes
\[
 n_a\text{ is prime}\quad\Longleftrightarrow\quad
 [z^{T+d}]\sum_{2\le c\le C}\chi_0(c)\frac{z^c}{1-z^c}=0.
\]
A prime has no divisor in this range, and a composite has a prime
divisor at most \(\sqrt{n_a}\). Every positive contribution can set a
single flag. This is trial division expressed as a common series.
Literal traversal still reaches a square-root cutoff. The output
size gives no corresponding bound on evaluation time.

These formulas use the original numbers, so the [fresh walk probability](grid_radial_walk.md#why-these-short-moves-preserve-the-chance-of-a-hit)
above 50.2680778% for all 62 rows applies to finding an eligible prime
with exact flags and completed verification. This probability averages
over new inputs. The [5 modulo 8 construction](grid_radial_theta.md)
changes the numbers and has a different probability bound.

## A weight-one option modulo four

The [record-23 prime](grid_radial_eisenstein.md#field-and-assignment)
\(r\mid q\) is 3 modulo 4. Use the odd character
\(\chi(c)=\chi_0(c)(c/r)\) and the signed coefficient
\(F(m)=\sum_{c\mid m}\chi(c)\).
This is a weight-one Eisenstein coefficient. In the primitive series
for \(\psi(c)=(c/r)\), the positive coefficients are
\(\sum_{c\mid m}\psi(c)\). Deleting the primes of W from the summation
variable amounts to applying
\(\prod_{p\mid W}(1-\psi(p)V_p)\), where \(V_p G(z)=G(z^p)\).
The resulting coefficients have the required imprimitive character.
[Related weight-one divisor series](grid_record_weight.md#two-weight-one-versions-on-the-linear-grid)

Again \(F(T+d)=F(n_a)\). Since \(n_a=1\bmod r\), we have
\(\chi(n_a)=1\). A factor \(p^e\parallel n_a\) contributes
\(e+1\) when \(\chi(p)=1\). When \(\chi(p)=-1\) it contributes one
for even e and zero for odd e. The cases with negative sign and odd
exponent occur an even number of times. If any occur, then
\(4\mid\tau(n_a)\) and \(F(n_a)=0\). Otherwise the discarded factors
of the ordinary divisor count are odd. Consequently
\[
 F(T+d)=2\bmod4\quad\Longleftrightarrow\quad
 \tau(n_a)=2\bmod4\quad\Longleftrightarrow\quad
 n_a=p^{4u+1}s^2,\quad p\text{ prime},\quad p\nmid s .
\]
The final condition follows by counting the factors of two in
\(\prod_{p^e\parallel n_a}(e+1)\). Squares give odd counts. This
extends the [inert-prime parity argument](grid_seven_rotation.md#what-counts-as-a-match)
to all the original screened labels with one character. A composite
mark can arise, as in the toy label \(15041=13^2\cdot89\).

## How much does one row compress?

The [earlier complementary-divisor calculation](grid_radial_crowd_window.md)
used \(T/(p-1)\) to encode a prime's position in a fractional sum.
Here \(T+d\) is the index of a divisor series. Among the saved scales
920,476 have at least one surviving row. The smallest and largest
spans \(\max d-\min d\) of a row are respectively
\(2828995756083434722837265850\) and
\(79211881232583686591596727520\). Summing all 62 separate inclusive
window lengths gives \(1495486969092994978769522232073\) positions.

One can partition a row into shorter windows. For example write
\(a=bh\) with b supported on \(2,3,5,7\) and h coprime to those primes.
At fixed h use \(W_0=2^6 3^3 5^2 7^2=2116800\), center
\(2qkhW_0\) and offset \(W_0/b\). The same series still works.
The [factor screen](grid_radial_walk.md) uses 13,163 possible high
parts, so this saves width at the cost of many centers.

## Lower bound for redesigning a single interval

Fix any certified q in the [seed range](grid_radial_seed.md#distribution-of-the-product).
Choose any set of distinct scales \(1\le a\le A=2^{35}\) and positive
integer multipliers \(d_a<q\) before sampling the row multiplier k.
Allow the entire set of scales, including those later eliminated.
Suppose that the positions \(m_a=d_a(1+2qka)\) lie in an interval
of span B. We can take \(B<q\) since otherwise the conclusion follows
immediately. For two positions,
\[
  2qk(a d_a-b d_b)=(m_a-m_b)-(d_a-d_b).
\]
Its absolute value is below \(2q\). Thus all the products \(a d_a\)
equal one integer J, and the span is exactly the span of the \(d_a\).
For a chosen set of scales the least possible J is their lcm. The
lower bound allows any J, including redesigned scales beyond the
divisors of the original W.

Draw k uniformly in the original interval or its shortened form before
revealing any new screen residues. Both lengths exceed
\(2^L,\ L=332192810-110948864-1=221243945\).
Use \(C(a)=2a/\varphi(2a)\). A [Brun–Titchmarsh upper bound](grid_radial_forecast.md#limits-of-selecting-from-additional-remainders)
for the progression of stride \(2qa\) gives
\[
 \Pr(\text{row contains a prime}\mid q)
 \le\frac{2(1+2^{-492})}{L\log 2\,(1-2^{-492})}
                  \sum_a C(a).
\]
The two small corrections cover \(q/\varphi(q)\) and optional
conditioning on \((k,q)=1\). For 50% the weight sum must exceed
38,338,654. The maximum \(C(a)\) is at most the product
\(\prod_{p\le29} p/(p-1)<6.331229\) because the next primorial
exceeds \(2A\). Using unrounded bounds gives at least 6,055,484 scales.
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

For \(\theta=1/4,\ \beta=7/100,\ c_2=1,\ c_p=p/(p-1)\) at odd p,
\[
 \begin{aligned}
 \sum_{a\mid J,\,a\le A} C(a)
 &\le 2 A^\theta\prod_{p^e\parallel J}
       \left(1+c_p\sum_{j=1}^{\min(e,35)}p^{-j\theta}\right)\\
 &\le 2 A^\theta J^\beta\prod_p
      \max_{0\le e\le35}
      \frac{1+c_p\sum_{j=1}^e p^{-j\theta}}{p^{e\beta}}
 <187114 J^\beta.
 \end{aligned}
\]
The first line weights each eligible scale by
\((A/a)^\theta\ge1\). At \(p\ge73\),
\(1+c_p p^{-\theta}<p^\beta\) by monotonicity and the check at 73.
Raising the left side to e dominates the local numerator, so the
maximum is one. The replay evaluates the remaining finite product.

* If \(\min d_a\le B\), the weight sum forces \(\log_2 J>109.69\).
  Since \(J\le AB\), we obtain \(B>2^{74.69}\).
* If \(\min d_a>B\), the ratio of largest to smallest scale is below
  two. Each odd part therefore occurs at most once. Omitting the
  \(p=2\) factor from the product and counting odd parts gives the smaller
  constant 55,573, hence \(\log_2 J>134.71\). For m distinct scales,
  \[
        B=J(1/a_{\min}-1/a_{\max})\ge J(m-1)/A^2>2^{87}.
  \]

These width bounds apply to a predetermined single family of the
specified form. A dense scan writing one bit per position costs over
377 years even in the first case at the [320 GB/s bandwidth](grid_radial_walk_budget.md#writing-the-shared-powers).
The result permits methods operating only on requested offsets.

## Can two walk rows occupy the same short interval?

Fix the saved q and distinct original residues and any walk moves.
Over a fresh uniform start, the chance that **any** two distinct
rows admit such positions with \(B<q,\ d_a,d_b<q\) is below
\(2^{-96000000}\). This allows selecting both scales and multipliers
after the start is given.

The same subtraction would force \(a d_a k_i=b d_b k_j\).
For \(g=(k_i,k_j)\) this gives \(k_i/g\mid b d_b\), hence
\(g>2^{L-35-110948864}=2^{110295046}\).
On each wrap interval of the [walk](grid_radial_walk_budget.md#what-the-selector-learns),
\(\Delta=k_i-k_j\) is a fixed nonzero integer of magnitude below
\(2^{222000000}\). Nonzero follows from the distinct residues modulo
\(D=P_{65536}/2\), with \(P_x\) the primorial through x. There are at most
\[
 \tau(|\Delta|)\le
 (222000001)^{6542}2^{222000000/16}<2^{14100000}
\]
possible divisors. Indeed the 6,542 smaller primes each allow at most
222,000,001 exponents. For primes above 65,536 use \(e+1\le2^e\le p^{e/16}\).

For each such divisor g, the event of occupying this interval and
having \(g\mid k_i\) has probability at most \(D/g+1/M\), where
\(M>2^L/D\) is the size of the start space. This follows from the
affine form of slope D on the interval. Sum this bound over at most
62 intervals and \(\binom{62}2\) row pairs, using \(D<2^{94026}\).
The claim concerns random starts and leaves the specific saved start
as a separate deterministic instance.

## Replay

The script builds the three toy series directly, checks the numerical
bounds with Arb, verifies the saved row and mask digests and reconstructs
the forbidden classes at all primes dividing W. It checks the existing
record-23 witness for the optional signed series.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_shift.py
~~~
