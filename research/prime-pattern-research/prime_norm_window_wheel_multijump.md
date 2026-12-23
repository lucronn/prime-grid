# Sharing a short relation across many vertical words

## Protocol · 2026-12-20

Keep the widest [signed progression](prime_norm_window_wheel_extension.md)
and the [rank eliminator](prime_norm_window_wheel_jumps.md).
Ask whether a single short relation can work on an interval
of vertical low words before any of their separate bases
are built. Fix a rank. Permit the leading spatial pair of
the normal form to be rational polynomials of the word,
and allow arbitrary lower coefficients and different
integral representatives modulo the conic at each word.
Choose all these after seeing the full start.

Predict that at both sufficient quadratic and cubic
cutoffs, even word degree \(2^{20}\) cannot give a nonzero
shared row on \(2^{21}+7\) consecutive words. For degree
128 in the word, test arbitrary, disconnected domains
chosen after the draw. Try to force at least \(2^{36990}\)
different rows to cover the low words of just one rank.
Use the saturated leading lattice over the local integers,
the forced dyadic slope, and the discriminant after
scaling the word to a variable of radius four.

Test every vertical word at dyadic precisions 3 through
8 using the physical low class \(72t+17=1\bmod 2^s\).
Compare the two leading generators at degrees 1 through
5 with the conic slope, including nonprimitive linear
combinations. Test the integral change of variables and
monic reduction directly, including a wrong sign. Check
the scaled polynomial valuation on primitive linear
pairs and the interpolation loss on consecutive and
separated nodes. Include controls with a missing node,
an invalid normalization and a divisible leading pair.
Require exact physical margins for both cutoffs. Reject
on any failed implication. Keep computations symbolic
at the large sizes, use one low-priority offline thread
and tiny integer controls without fitting, predictive
holdouts, production tests, GPU or cloud.

## Result

Both predictions hold. At the quadratic and cubic
precisions of the [single-block reader](prime_norm_window_wheel_jumps.md),
a uniformly strict short row cannot cover **2,097,159
consecutive low words** even with word degree
1,048,576 in its leading pair. With degree at most 128
and an arbitrary disconnected domain, a row covers
at most **262 residue classes modulo \(2^{37000}\)**.
An explicit collection covering every low word for
one rank therefore needs more than \(2^{36991}\) rows.

These bounds concern sharing the initial vanishing
relations. The integrality hypothesis is the one used
to obtain them from the conic. Low-degree formulas in
additional inputs such as the modular horizontal root,
an implicit evaluation of a large collection, or an
argument directly about the final rank equation require
separate analysis.

### What can vary

Set \(r=166096404,\ T=2^r,\ A=2^{110730963}\) and
\(S=2^s,\ H=T/(8S)\). Take either
\[
    (p,s)=(2,102213180)\quad\text{or}\quad(3,97703776).
\]
Fix any rank of any accepted start on the widest draw,
with level \(t\) and \(72t+17=1\bmod S\). For vertical
word \(j\) let \(x_j\) be the unique horizontal low
word satisfying \(F(x_j,j)=t\bmod S\), with
\(F(x,z)=2x^2+x+9z^2-2z\). Write
\[
 x=x_j+Su,\quad z=j+Sv,\quad V=9v,\quad Y=9j-1,
 \quad \ell=9(4x_j+1),\quad B=2Y,\quad
 c=9(t-F(x_j,j))/S .
\]
The exact conic and forced low coefficient satisfy
\[
 G=S(18u^2+V^2)+\ell u+BV-c=0,\qquad
 \ell^2=9(72F(x_j,j)+17)-72Y^2
           \equiv D(Y)=9-72Y^2\bmod S.
\]

For each covered word let the normal row have degree
at most \(p\) in \(u,V\) with \(V\)-degree at most one,
reducing by \(G\). It must agree modulo \(G\) over
the rationals with a polynomial integral in \(u,v\).
The latter may have arbitrary degree and vary freely
from word to word. Require weighted one-norm strictly
below one at weights \(H,9H\), as for a short row
after fixing the rank. Take \(k\) to be the largest
actual spatial degree on this domain. Its top terms are
\[
     a(j)u^k+b(j)u^{k-1}V.
\]
Only this pair must be rational polynomials in the
ordinary integer \(j\), of degree at most \(m\), fixed
on the domain. All lower coefficients can vary freely.
The pair can vanish at some covered words. Require
at least one nonzero normal row somewhere on the
domain. A row of spatial degree zero would have to be
an integer of magnitude below one, as also follows
from the local argument below.

### All integral representatives force the same slope

Work over the rational numbers with odd denominator.
Adjoin \(h=18u^2+V^2\). The conic eliminates \(u\)
by \(\ell u=c-Sh-BV\), since \(\ell\) is odd.
The resulting ring on \(h,V\) has one relation
\[
  (\ell^2+18B^2)V^2
  =\ell^2h-18(c-Sh)^2+36B(c-Sh)V.
\]
The leading coefficient in \(V\) is a unit, giving
the free basis \(1,V\) over the polynomial ring in
\(h\). The resulting expansion of any integral
representative has coefficients integral at two.
In the ordinary rational normal form substitute
\(h=(c-\ell u-BV)/S\). On the highest spatial terms
use the formal symbol \(\omega=V/u,\ \omega^2=-18\).
The pair \(h^k,Vh^{k-1}\) has top columns
\[
     (-1)^k(\ell+B\omega)^k/S^k,\qquad
     (-1)^{k-1}\omega(\ell+B\omega)^{k-1}/S^{k-1}.
\]
Their determinant up to sign is
\(\ell(\ell^2+18B^2)^{k-1}/S^{2k-1}\), which is
nonzero. Thus no higher terms in this basis can hide
by cancellation. This proves the leading restriction
even for input representatives of arbitrarily high degree.

At every odd prime use \(G(u,9v)/9\), monic in \(u\)
up to the unit \(2S\). Its normal form is integral at
that prime in \(v^k,uv^{k-1}\) at the top degree.
These form a basis of the top pair over the rationals,
by \(V^2=-18u^2\) at that degree. Converting to
\(u^k,u^{k-1}V\) costs a denominator dividing \(9^k\).
Combining the local conclusions, put
\[
 \alpha(j)=9^k S^k a(j),\qquad
 \beta(j)=9^k S^k b(j).
\]
Both values are ordinary integers on the domain.
If \((\ell+B\omega)^k=a_k+b_k\omega\), the two
displayed columns force
\[
 a_k\beta-b_k\alpha=0\bmod S,\qquad
 |\alpha|,|\beta| < (9S/H)^k < 2^{k(2s-r+7)}.        \tag{1}
\]
The magnitude bound follows from weighted smallness.
For a constant normal form the two local bases give
integrality directly.

### Eliminating the horizontal root

Expand \((\ell+2Y\omega)^k\) and replace each
\(\ell^2\) by \(D(Y)\) modulo \(S\). For even \(k\)
write \((a_k,b_k)=(P,\ell Q)\), and for odd \(k\)
write \((a_k,b_k)=(\ell P,Q)\), always modulo \(S\).
The resulting integer polynomials have
\[
 P(0)=9^{\lfloor k/2\rfloor},\qquad
 [Y]Q=2k\,9^{\lfloor(k-1)/2\rfloor}.
\]
The degrees are at most \(k\), with the part carrying
the extra \(\ell\) of degree at most \(k-1\).

Let \(\nu\) be the minimum two-adic coefficient
valuation across \(\alpha,\beta\) as rational polynomials.
It may be negative. The substitution \(j=(Y+1)/9\)
preserves this minimum since both directions are
integral at two. If \(\nu\ge s\), the lower bound on
\(\nu\) below already holds. Otherwise divide both
polynomials by \(2^\nu\), obtaining \(A_0,B_0\)
integral at two and at least one primitive there.
Put \(U=PB_0,\ Z=QA_0\). At every covered node,
equation (1) gives \(R(Y)=0\bmod 2^{s-\nu}\) for
\[
 R(Y)=
 \begin{cases}
 U^2-D Z^2 & k\ \text{even},\\
 D U^2-Z^2 & k\ \text{odd}.
 \end{cases}
\]
Its degree is at most \(d=2(m+p)\). Squaring the
congruence keeps the original precision.

For any polynomial \(f\) let
\(\mu(f)=\min_i(v_2([Y^i]f)-2i)\), the coefficient
valuation after substituting \(Y/4\). This is additive
on products by reducing primitive polynomials modulo
two. Since \(\mu(D)=-1\), the two terms in \(R\)
have opposite valuation parity whenever both are
nonzero. There can be no cancellation at the minimum.
One of \(A_0,B_0\) has \(\mu\le0\). Also
\(\mu(P)\le0,\ \mu(Q)\le v_2(k)-1\) by their indicated
coefficients. It follows that
\[
 \mu(R)\le 2v_2(k),\qquad
 \min_i v_2([Y^i]R)\le 2d+2v_2(k).                \tag{2}
\]
This holds as well when just one term is present.

### Counting possible domains

For any \(d+1\) distinct covered words let \(L\)
be the largest valuation of a Lagrange denominator
\(\prod_{b\ne a}(Y_a-Y_b)\) among them. Interpolation
of the values of \(R\) gives coefficient valuations
at least \(s-\nu-L\). Thus (2) implies
\[
                 \nu\ge s-L-2d-2v_2(k).
\]
All nonzero integral values of \(\alpha,\beta\)
have magnitude at least \(2^\nu\). Combining this
with (1) rules out the domain whenever
\[
        s-L-2d-2v_2(k)-k(2s-r+7)>0.              \tag{3}
\]

For consecutive words \(L=v_2(d!)\le d-1\).
For words in different classes modulo \(2^b\) use
\(L\le d(b-1)\). The factor nine in each difference
is odd. The smallest positive margins in (3) over
\(1\le k\le p\) are

| Spatial degree | Consecutive, \(m=2^{20}\) | Different classes, \(m=128,\ b=37000\) |
| ---: | ---: | ---: |
| 2 | 19,261,785 | 15,932,992 |
| 3 | 3,478,838 | 76,049 |

In the second case a domain can meet at most 262
classes, including words where the top pair vanishes.
The whole interval \(0\le j<S\) meets all \(2^{37000}\)
classes. Overlap cannot reduce the required collection
below \(2^{37000}/262>2^{36991}\). Even at \(10^{18}\)
complete row evaluations per second, one explicit pass
already exceeds \(2^{36906}\) years. This precedes all
setup, other ranks, proof and independent replay in
the [50% calendar](prime_norm_window_wheel_sitecost.md).
The argument holds on every accepted start and uses
no conjecture about prime counts. It gives no measured
calendar gain. The next test is to let the coefficient
pair depend also on the actual modular horizontal root,
which might realize the forced slope directly. Such a
test must charge finding and using that root over a
whole block.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_multijump.py
~~~

The [replay](prime_norm_window_wheel_multijump.py)
checked 10,080 local pairs, including 5,040 divisible
ones, 1,200 primitive polynomial pairs and 2,400
interpolation bounds. Reversing the mixed sign failed
at all 504 words. Reversing the slope failed on 6,480
pairs and doubling the available precision failed on
4,434. All 1,200 unnormalized controls broke the
primitive valuation bound. Five examples showed the
need for the last interpolation node. These are
identity checks. Independent proof review remains open.

An initial FLINT constructor rejected a tuple. With
the list correction the replay passed. Together the
two runs used .20 CPU and .33 summed wall seconds
on the M4, peak RSS 27,557,888 bytes.
