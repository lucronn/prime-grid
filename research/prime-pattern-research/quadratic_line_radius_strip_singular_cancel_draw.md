# Forcing a common factor by interlacing arithmetic progressions

## Protocol · 2026-12-19

In the [circle schedule](quadratic_line_radius_strip_singular_homogeneous_iid.md)
replace the two independent starts with two residues
of one base progression. Write \(M\) for the physical
geometric stride and \(d\) for the spacing in coefficient
indices. Determine the maximum fraction of the denominator
degree that cancels with \(1+\alpha^c q^d\), including
after the common sections. Require distinct tags and
charge at most one proof and independent replay.

* Test \(d=M/2\) at \(n=3730208\) per arm. Predict
  exact reduction to one progression and a lower bound
  above half using the diagonal term with a common rate.
  Compare \(n=2^{22}\) and a mismatched phase. Check
  \(d=M/3\) and \(2M/3\) at the same tuned width.
* For a margin above .504, test \(n=2^{22}\) on two
  distinct uniformly sampled classes out of 13. Use
  an element of order \(2^{26}+1\). Bound the missed
  probability using a deterministic inequality on all
  class counts and first and pair bounds on the full
  reference grid. Check the exceptions at counts three,
  four, five and six and a failed stronger inequality.
  Compare the same bound on 12 classes. Account for
  the prime divisors above the wheel in index gaps.
* In miniature fields test literal polynomial gcds,
  inseparable powers, admissible and inadmissible
  phases. At dyadic proof heights 9, 11 and fresh
  13, 15 on a wheel through five, compare both
  rational recurrences with direct divisor markers.
  Include the first and last class, all unordered
  class pairs, and conditional dependence of counts.
  Check both proof paths against trial primality.
  Reject any failed identity. Use one low-priority
  thread and no full-size powers.

## Half the denominator, or a larger probability margin

For two complete equal-width arms starting at distinct
positions below a common stride, **one half** is the
largest fraction of denominator degree that can
cancel. It is attainable at every draw. At 3,730,208
positions per arm the resulting 48-bit answer has a
**.500000047856568** lower success probability under
Dirichlet GRH, conditional on exact affordable acquisition,
proof and replay. It reduces to the [single progression](quadratic_line_radius_strip_singular_one_word.md).

There is also a **.504812796356428** bound with guaranteed
**1/13 cancellation** using one 52-bit answer. Select
two of thirteen residue classes, each of width \(2^{22}\).
An inequality for the prime counts in all thirteen
classes gives the extra margin. Only the two selected
classes need to enter the coefficient. Neither bound
uses independence of the two selected prime counts.

### Exact cancellation

Write \(P=2^k+1\) for even \(k\), and let \(\alpha\)
have order \(P\) in the field of \(2k\) binary coordinates.
For \(0<d<M\) put \(g=\gcd(M,d),\ r=M/g,\ s=d/g\).
The two normalized binomials
\[
                  1+\alpha^c q^d,\qquad 1+\alpha q^M
\]
have a nontrivial common factor exactly when
\(rc\equiv s\bmod P\). Indeed a common root gives the
congruence by raising the two equalities to \(r,s\).
Since \(\gcd(r,s)=1\), compatibility forces
\(\gcd(r,P)=1\). Take \(\beta=\alpha^{r^{-1}\bmod P}\)
and \(y=\beta q^g\). The ratio becomes
\[
          \frac{1+y^s}{1+y^r}
           =\frac{1+y+\cdots+y^{s-1}}{1+y+\cdots+y^{r-1}} .
\]
The Euclidean algorithm on the exponents gives gcd
\(1+y\), including in characteristic two when one
exponent is even. Its degree is \(g=M/r\), so the
fraction canceled is at most \(1/2\). Shifting by
whole periods preserves the gcd degree for compatible
phases. If \(d=jM,\ c=j\bmod P\), full cancellation
simply truncates the common progression by removing
an overlapping prefix. This is the same start residue.

The two length-\(n\) lists of tag exponents
\([0,n)\) and \(c+[0,n)\) are disjoint modulo \(P\)
exactly when \(n\le c\le P-n\) for the least residue.
The designs below meet this condition by injecting
their whole reference grid into the circle.

## Sampling a reference progression

Use the [enlarged fixed prefix](quadratic_line_radius_strip_singular_homogeneous_margin.md)
with
\[
 \begin{gathered}
 X=2^L,\quad L=332192807,\quad a=117510945,\quad
 D=2^a,\quad Y=2^{25},\quad m=3D\prod_{5\le p\le Y}p,\\
 J=2^{166098000},\qquad B=2^{166097000},
 \end{gathered}
\]
where the product is over primes. Take \(C\) the first
integer above \(X\) with \(C=-1\bmod D,\ C=1\bmod(m/D)\)
and \(T\) the first multiple of \(m\) above \(2X\).
Draw independent uniform integers \(0\le u<J,\ 0\le b<B\).
Form the reference labels
\[
      S_0=T+mb,\qquad N_i=C+mu+iS_0,\qquad 0\le i<rn .
\]
Select two classes \(0\le p<q_0<r\). Their physical
stride is \(rS_0\), and their starts are \(N_p,N_{q_0}\).
Both starts are below \(rS_0\). Given the stride
and the pair of classes, the second start is a
deterministic translate of the first. Each designated
class still has \(J\) distinct available first labels.
Only the parameters and selected labels are needed
in a draw. The full grid is used for counting.

All reference labels are \(7\bmod24\), sieve units
through \(Y\) and \(-1\bmod D\). With
\(U=L+\operatorname{bits}(2rn-1)\) they obey
\[
 10^{99999999}<X\le(1+2i)X<N_i<
 (1+2i)X(1+2^{-300})<2^U<D^3/4 .
\]
Here \(\log_2m<166085108\) and \(rn<2^{26}\) in
every test. Thus all labels admit the
[centered Riesel proof](quadratic_line_radius_strip_singular_riesel_window.md).

Let \(M_0=S_0/24,\ M=rM_0,\ \delta=q_0-p,\)
\(d=\delta M_0,\ I=q_0+r(n-1),\ A=(N_I-7)/24\).
Choose \(\beta\) of order \(P>rn\), with
\(\gcd(P,r)=1\), and set \(\alpha=\beta^r\).
For the Euler product \(E(z)=\prod_{j\ge1}(1+z^j)\)
in characteristic two, request
\[
 \boxed{
 [z^A]\, E(z)^7\frac{1+\beta^\delta z^d}{1+\beta^r z^M}
  =\sum_{\substack{0\le i\le I\\i\bmod r\in\{p,q_0\}}}
              \beta^{I-i}\big(\tau(N_i)/2\bmod2\big) .}
\]
The [Euler marker](quadratic_line_radius_strip_singular_one_word.md)
is exact. Since \(N_0<S_0\), both geometric sums
have precisely \(n\) terms. Every tag is distinct
as \(I<P\). The relative exponent is
\(c=\delta r^{-1}\bmod P\), and the gcd degree
is \(M_0\gcd(r,\delta)\). At \(r=13\) every
class pair cancels exactly one thirteenth.

Use \(k=24\) for two or three classes and \(k=26\)
for twelve or thirteen. The latter field uses
\(z^{52}+z^3+1\), verified by the full Frobenius
test and gcds at 4 and 26. Its \(\beta\) is hexadecimal
**c6d27ccd2b0df**, with \(\alpha=\beta^{13}\)
equal to **e28a31973c3dd** in ascending polynomial
bit order. The [replay](quadratic_line_radius_strip_singular_cancel_draw.py)
uses the prime divisors of \(P\) to verify the generator.
The old 48-bit field uses \(\beta=\mathtt{fed891dbe6c9}\).

For a pair \(x,y\) of distinct circle tags,
\(xy=(x+y)/\overline{(x+y)}\), with conjugation by
the \(2^k\)-th power. The pair sum cannot have norm
one as the group order is prime to three. Apply the
[circle decoder](quadratic_line_radius_code.md), walk
the two selected tag lists, validate the count and
sum, then submit one recovered label for proof.
Charge all cases with at least three primes on the
two selected classes as failures, including bogus
singleton or pair reports. A failed proof ends the
run. Debit any marked composite in either class.

### What the reduction leaves

At \(r=2\), \(d=M/2\), the denominator is exactly
the square of the numerator. Reduction leaves
\(1/(1+\beta z^{M_0})\) and a single row of length
\(2n\). This also identifies the disjoint tag sets
with the even and odd powers of \(\beta\).
At \(r=3\), with \(y=\beta z^{M_0}\), the residual
denominator is \(1+y+y^2\) and the numerator is
one or \(1+y\). At \(r=13\) the reduced denominator
has 13 terms and the numerator has \(\delta\) terms.
The two-binomial representation often uses fewer
operations. The surviving coefficient kernel is the
same two residue classes in either representation.

All exponents of the rational factor are multiples
of \(m/24\). Pass the factor unchanged through the
58,755,471 fixed base-four sections and divide the
exponents by \(m/24\) after the fixed odd section.
The ratio \(d/M\), phases and relative cancellation
are preserved because both exponents scale together.
The [common input calculation](quadratic_line_radius_strip_singular_homogeneous_margin.md)
still leaves degree at least \(2^{166107699}\) at
the first position. Cancellation removes no selected
marker and gives no measured reduction of this cost.

## Probability bounds for the dependent arms

Write \(V=\varphi(m)/m,\ \epsilon=2^{-120}\),
\(x_i=1/(V\log((1+2i)X))\). Use the
[independent finite wheel interval](quadratic_line_radius_strip_singular_one_word_check.py)
\(.03240017066179<V<.03240017180909\).
Bound the \(x_i\) between \(l,h\) from the upper
wheel and \(U\log2\) or lower wheel and \(L\log2\),
respectively, with outward log rounding and
\(\epsilon\) padding. The [complete progression calculation](quadratic_line_radius_strip_singular_one_word.md)
under Dirichlet GRH gives marginal error below
\(\epsilon\). For different reference indices \(i<j\)
the joint upper bound is
\[
 x_i x_j\prod_{\substack{p\mid j-i\\p>Y}}\frac{p}{p-1}
                      +\epsilon .
\]
Indeed set \(w=u+ib\), enlarge the image to the
rectangle of widths \(J+iB,B\), and for fixed \(w\)
count the second primes with step \(m(j-i)\).
Any nonunit class gives no prime as every label
exceeds the modulus. Otherwise the extra factors
shown are the change in inverse totient ratio.
Count the first primes on the \(w\) progression.
The enlargement and endpoint errors are covered by
\(B\,rn/J<2^{-300}\) and
\(\lceil U/2\rceil+30+300<166097000\). Since
\(rn<Y^2\), at most one extra prime can enter.

The [square-cofactor debit](quadratic_line_radius_strip_singular_homogeneous_margin.md)
per selected position is
\[
 e=\frac{62}{(166098000-120)\log2}
       \left(\frac4{25Y}+\frac1{Y^2-1}\right)
      +2^{-60}+2\epsilon <2.569\cdot10^{-15}
\]
with the first term rounded up at \(10^{-24}\).
Only selected positions can contaminate the answer.

### Two or three classes

Here \(rn<Y\), so every pair has the uninflated
bound. With \(K\) the number of primes on the
selected \(w=2n\) positions,
\([1\le K\le2]\ge K-\binom K2\).
Keep the same \(x_i\) in the first and pair terms.
The identity
\[
 \sum_i x_i-\sum_{i<j}x_ix_j
  =\tfrac12+\tfrac12\sum_i x_i^2
                -\tfrac12(1-\sum_i x_i)^2
\]
gives the floor
\[
 \tfrac12+\tfrac12w l^2
 -\tfrac12\max\{(1-wl)^2,(1-wh)^2\}-we-w^2\epsilon .
\]

| Classes | Width per arm | Canceled degree fraction | Net floor |
| ---: | ---: | ---: | ---: |
| 2 | 3,730,208 | 1/2 | .500000047856568 |
| 2 | 4,194,304 | 1/2 | .492260415421034 |
| 3 | 3,730,208 | 1/3 | .500000047856568 |

At the tuned width the gain from the diagonal exceeds
\(6.7020\cdot10^{-8}\), the squared mean loss is below
\(1.007\cdot10^{-14}\), and the debit is below
\(1.917\cdot10^{-8}\). The larger width's certificate
falls short. The [conditionally iid calculation](quadratic_line_radius_strip_singular_homogeneous_iid.md)
uses two independent start draws given the stride.
For this interlacing one start fixes the other.

### Two classes selected after forming the grid

For \(r=12,13\) take \(n=2^{22}\), and independently
choose a uniform unordered pair among \(D_r=\binom r2\)
possibilities. Use 128 fresh bits and reject the final
incomplete multiple at cost at most \(D_r/2^{128}\).
The choice can precede any coefficient calculation.
Let \(K_i\) count primes in class \(i\) and set
\[
 K=\sum_i K_i,\quad W=\sum_i\binom{K_i}2,\quad
 T_\times=\sum_{i<j}K_iK_j,\quad
 H(k)=[1\le k\le2]-k+\binom k2 .
\]
The gain over the elementary pair bound satisfies
the deterministic inequality
\[
 \boxed{\displaystyle
 \sum_{i<j} H(K_i+K_j)\ \ge\
          2(W-1)-\frac{(K-9)^2}{9}.}
\]

For \(i\ge4\), \(3H(i)\ge\binom i2\).
When paired with \(j\ge4\) one has
\(H(i+j)\ge H(i)+H(j)\), and for \(0\le j\le3\)
one has \(H(i+j)\ge H(i)+2\binom j2\).
Thus with even one count above three, each large
count contributes at least \((r-1)H(i)\) across
its incident edges, and each small one contributes
at least twice its pair count. This already gives
\(2W\). Otherwise let \(u,v,w\) count classes with
one, two and three primes. Then \(W=v+3w\) and
\[
 \sum_{i<j}H(K_i+K_j)
          =2uw+2\binom v2+5vw+9\binom w2 .
\]
For \(w=0\) the deficit below \(2(W-1)\) is
\(-(v-1)(v-2)\). At \(w=1\) it is
\(4-2u-2v-v^2\), and at \(w=2\) it is
\(1-4u-7v-v^2\). For \(w\ge3\) it is negative.
The only positive \((K,\text{deficit})\) pairs
are \((3,4),(4,2),(5,1),(6,1)\). The quadratic
penalty covers them all. Replacing nine in the
denominator of the penalty by ten fails at three
and six.

The count of credited unordered pairs is
\[
 (r-1)(K-W)-T_\times+\sum_{i<j}H(K_i+K_j).
\]
Combine the inequality **before** taking moment
bounds, using \(K^2=K+2(W+T_\times)\). Put
\[
 c=(1+1/Y)h^2+\epsilon,\quad
 \mu=rnl,\quad w_*=r\binom n2c,\quad t_*=D_r n^2c .
\]
The coefficients on \(W,T_\times\) are both negative,
so only upper joint bounds are needed. A net floor is
\[
 \frac{(r+8/9)\mu-(r-3+2/9)w_*-(1+2/9)t_*-11}{D_r}
                  -2ne-D_r/2^{128}.
\]
No independence of counts within the grid enters.

| Classes | Reference positions | Selected positions | Net floor |
| ---: | ---: | ---: | ---: |
| 12 | 50,331,648 | 8,388,608 | .499518830785890 |
| 13 | 54,525,952 | 8,388,608 | **.504812796356428** |

At thirteen the elementary part is .4922602869 and
the correction at the same moment endpoints adds
.0125525309 before the debit. The result shows a
strictly positive margin with forced cancellation.
It leaves the best intermediate ratio open.

## Cost and tests

Use the [two Riesel trace paths](quadratic_line_radius_strip_singular_riesel_window.md)
and the centered gap test. At \(N\) require
\((2+\sqrt3)^{(N+1)/4}+(2-\sqrt3)^{(N+1)/4}=0\bmod N\).
Writing \((N+1)/D=Dc'+t,\ -D/2\le t<D/2\), also
require \(c'=0\) or \(t^2+4c'\) nonsquare. The
criterion is deterministic independently of GRH.
For \(p=U-a-1,\ s=a-2\), count \(2p+s\) squares
per proof path and \(8p+3s\) combined linear operations.
Both paths at 6.6899224 ms per square take about
84.69 days with fusion and 108.65 days at 1 ms per
linear operation. The base draw costs 41,524,375
random bytes, with another 16 for the uniform
pair selection. Reserve 75 days for the wheel,
sampling, tag lookup, gap checks, certificates,
validation and retries and 1 ms per selected position.

| Classes and width | Squares per path | Fused seconds left | Separate linear seconds left |
| --- | ---: | ---: | ---: |
| 2 at 3,730,208 | 546,874,713 | 17,731,440 | 15,661,452 |
| 3 at 3,730,208 | 546,874,715 | 17,731,440 | 15,661,452 |
| 13 at 4,194,304 | 546,874,719 | 17,730,512 | 15,660,524 |

These limits include all coefficient acquisition,
common sections, numerator generation, field arithmetic,
temporary storage and extraction. A method that scans
the whole reference grid must also pay for the omitted
classes. The arithmetic reduction supplies no measured
timing for the input. The [direct project comparison](quadratic_line_deep.md)
remains 252,934–253,125 modeled T4-years for half odds.

The replay checked 4,200 sorted count vectors through
four in 12 and 13 classes. The stronger penalty failed
four times. Of 884 literal polynomial gcd tests on the
17-element circle, 36 had a nontrivial factor. They
included a wrong half-stride phase with gcd one.
All 150 singleton and pair checks at the ends of
the production tag intervals passed.

At reduced \(D=2^a,\ m=15D\) take
\(C=D(2D^{-1}\bmod15)-1,\ N_0=C+mu,\ S_0=(2+b)m\)
for \(u,b\in\{0,1\}\). Every label passes five.
Use two positions per class in \(r=2,3,13\) and
all pairs of classes. Compare both rational forms
on Euler coefficients against divisor counts at the
same addresses. Run both ladders and trial division
on every distinct label. For two classes check
factorization of the nonempty-prime events at fixed
stride by enumerating both starts.

| Heights | Answers | Visits | Distinct labels | Primes | Extra marks | Supports through two | Dependent strides |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 9, 11 | 656 | 2,624 | 138 | 43 | 3 | 601 | 1 of 4 |
| 13, 15 | 656 | 2,624 | 138 | 43 | 3 | 573 | 1 of 4 |

All answers, decodes through two and proof verdicts
agreed. These controls test identities. The target
probabilities use finite conditional bounds and await
independent review.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_cancel_draw.py
~~~

One M4 run used **1.10 CPU seconds, 1.13 elapsed
seconds and 37,748,736 bytes peak RSS**. No production
powers, GPU, cloud or training.
