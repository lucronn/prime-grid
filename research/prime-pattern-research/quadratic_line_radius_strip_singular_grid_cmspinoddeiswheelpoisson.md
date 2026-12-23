# Low height and address digits at an exact physical height

## Protocol · 2026-12-19

For the [386 joint starts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md),
count actual integer pairs on the exact requested height,
before the last address tests. Compare every class of the
first input height, first address and output address modulo
\(2^m\) with its uniform share. Require a simultaneous
relative error at most one half, first at 512 bits and then
at 3,235 bits. Bound the failure probability under the
joint start law. A uniform count on a complete residue
box alone would miss the exact height constraint.

Use a centered Gaussian series, complete quadratic sums
and a second moment across physical heights. Test the
complete residue count and compare exact small shells
with the divisor formula. Keep integer multiplicity,
distinct height pairs, distinct output addresses and
binary coefficients separate. No prime labels or fitted
parameters enter this test.

## A simultaneous bound

Write \(K=166490646,\ T=2^K,\ D=2^{111490646}\).
Use the odd wheel \(M\) of bit length \(\ell=47693\),
\(T'=M2^{K-\ell}>T/2,\ q_{\rm row}=2^{16}\) and
\(r=175/1024\). A start uses an even height
\(rT'\le y<T'\) with \(3\nmid y\). The other component
of the draw is its jointly sampled root \(x_0\).

Use the [reflected product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
with signed coordinates \(a,c=1\bmod 4\) and \(b,d\)
even. This chooses one of the two simultaneous signs
within each input. Define
\[
 \begin{aligned}
 R&=a^2+b^2,& W&=b^2+2ab-a^2,&
 n&=(R-1)/4,& e&=(W+1)/8,\\
 R'&=c^2+d^2,& W'&=d^2+2cd-c^2,&
 n'&=(R'-1)/4,& f&=(W'+1)/8 .
 \end{aligned}
\]
The integer pairs at the required height satisfy
\[
 Q=R+3R'=2y,\qquad n+3n'=Y=y/2-1.
\]
The full output has \(2x=W-3W'\) and
\(g=(x-1)/4=e-3f\). All these pairs lie in
\(|x|<\sqrt2 y\), since \(|W|\le\sqrt2 R\) and
equality is impossible for a positive integral radius.
Also \(R\ne0\bmod3\) precludes \(W=0\bmod3\)
by the nonsquare discriminant of \(W\) modulo three.
Thus \(3\nmid x\) automatically.

Count by the triple
\[
               \lambda=(n,e,g)\bmod 2^m .
\]
At fixed \(y\) this also specifies \(n',f\bmod2^m\)
by inverting three. Write \(A_y(\lambda)\) for that
integer count. The full shell at \(y=2^jv\) with
\(v\) odd has
\[
             A_y=2^{j-1}\sigma_1(v)\ge y/2>T/32.
\]
For any fixed integers \(m,c_0\ge1\), simultaneously
at **all 386 heights and all \(2^{3m}\) labels**,
\[
 \boxed{\left|A_y(\lambda)-2^{-3m}A_y\right|
               \le 2^{-3m-c_0}A_y}
 \qquad\text{except with probability below }
           2^{11m+56+2c_0-K}.                              \tag{1}
\]
The probability is over the actual joint starts. In
particular a low output class can be chosen after
seeing the root, and all descendants use the same
height. Summing labels gives the same relative error
for every coarser partition into unions of classes.

At \(c_0=1\) the exceptional bounds for \(m=512\),
\(3235\) and \(15000000\) are respectively
\(2^{-166484956},2^{-166455003},2^{-1490588}\).
Even \(m=15000000,\ c_0=700000\) gives a bound of
\(2^{-90590}\). The deepest of these estimates also
covers the shorter prefixes by summation. This is an
integer count before imposing the full period and
the odd wheel on the output.

## Exact centering at every rational frequency

Put \(B=2^{m+2}\) and \(z=(a,b,c,d)\). Use the
weight, zero outside the chosen orientations,
\[
 w(z)=1_{\rm oriented}(z)
             \big(1_{\lambda(z)=\lambda}-2^{-3m}\big).
\]
It has coordinate period \(B\). For \(k\ge2\)
the [oriented chart](quadratic_line_radius_strip_singular_grid_cmspinoddeistwist.md)
maps one oriented pair modulo \(2^k\) bijectively to
\[
           (n\bmod2^{k-1},e\bmod2^{k-2}).
\]
At \(k=2\), the two even values of \(b\) distinguish
the parity of \(n\). On lifting by \(2^k(i,j)\), the
changes of \(R,W\), divided by \(2^{k+1}\) modulo
two, are \(ai+bj,(b-a)i+(b+a)j\). The determinant
is odd.

For \(k\ge m+2\), fixing any \(Q\bmod2^k\) divisible
by four leaves \(n\) free, fixes \(n'\bmod2^{k-2}\)
given \(n\), and leaves both addresses free. There
are \(2^{3k-4}\) oriented quadruples per such
residue of \(Q\) and exactly \(2^{3k-4-3m}\)
per triple, four when \(k=m+2\). Thus the mean
absolute weight on the complete box is
\[
        \mu=2^{-5-3m}(1-2^{-3m})\le2^{-5-3m},
\]
using orientation fraction \(1/64\). More importantly,
the sum of \(w\) is zero on every such fiber.

Write \(\mathrm e(u)=\exp(2\pi i u)\). For coprime
\(p,q\) with \(q\ge1\), let
\[
       s=(B,q),\qquad R_0=q/s,\qquad
       L=\operatorname{lcm}(B,q)=BR_0.
\]
Define the normalized Fourier coefficients on the
complete box by
\[
 C(h)=L^{-4}\sum_{z\bmod L} w(z)
          \mathrm e\big(pQ(z)/q-h\cdot z/L\big).
\]
Then **\(C(0)=0\)**. Indeed the dyadic part of \(L\)
is at least \(B\). Condition on \(Q\) modulo that
part and on all four coordinates modulo the odd
part. By CRT the rational phase is fixed and the
weight sums to zero. This covers denominators with
arbitrarily small dyadic part, including odd \(q\).

For every \(h\),
\[
                     |C(h)|\le12\mu s^4/q^2.               \tag{2}
\]
To see this, split \(z=z_0+Bu\), with \(z_0\bmod B\)
and \(u\bmod R_0\). For one coordinate of quadratic
coefficient \(\eta\in\{1,1,3,3\}\), the inner
normalized sum has quadratic coefficient
\(p\eta B^2/s\bmod R_0\) and an integral linear
coefficient. Squaring its magnitude and differencing
with shift \(v\) leaves only
\(2p\eta B^2v/s=0\bmod R_0\), giving the upper
\[
          \sqrt{\gcd(2p\eta B^2/s,R_0)/R_0}.
\]
If \(R_0\) is odd then \(\gcd(B^2/s,R_0)=1\).
Otherwise \(s=B\) and this gcd is at most \(s\).
Since \((p,R_0)=1\), multiplying the four bounds
gives \(12s^2/R_0^2\). Averaging \(|w(z_0)|\)
proves (2).

## A uniform Gaussian estimate

Use the series
\[
 F_\lambda(\alpha+i/N)=
       \sum_{z\in\mathbb Z^4}w(z)\,
            \mathrm e\big((\alpha+i/N)Q(z)\big),
             \qquad N=16T.
\]
For each real \(\alpha\), Dirichlet approximation
gives coprime \(p,q\) with \(1\le q\le\sqrt N\),
\(|\beta|=|\alpha-p/q|\le1/(q\sqrt N)\), since
\(\sqrt N\) is integral. Put \(t=N^{-1}-i\beta\).
Then \(q^2|t|^2\le2/N\).

Poisson summation for the Gaussian gives
\[
 F_\lambda(\alpha+i/N)=\frac1{12t^2}
      \sum_{h\in\mathbb Z^4\setminus\{0\}}C(h)
         \exp\!\left(-\frac{\pi Q^*(h)}{2tL^2}\right),
 \qquad Q^*(h)=h_1^2+h_2^2+(h_3^2+h_4^2)/3 .
\]
The zero frequency has disappeared exactly. Since
\(\Re(1/t)=1/(N|t|^2)\), each exponential is
bounded in magnitude by \(\exp(-\pi|h|^2/H^2)\)
with \(H^2=6N|t|^2L^2\).

For every \(H>0\),
\[
          \sum_{h\ne0}\exp(-\pi|h|^2/H^2)<2H^4 .
\]
At \(H\ge1\), one-dimensional Gaussian Poisson
bounds the complete sum by
\(H^4(1+2/(\exp(\pi)-1))^4<2H^4\).
For \(H\le1\), each nonzero term is at most its
value at one times \(H^4\), since
\(\pi(H^{-2}-1)\ge4\log(1/H)\).
Combining with (2) gives
\[
 \begin{aligned}
 |F_\lambda(\alpha+i/N)|
 &\le72\mu N^2 B^4q^2|t|^2\\
 &\le144\mu N B^4\le18432\,2^mT .
 \end{aligned}
\]

## From Parseval to the joint draw

Parseval on \(0\le\alpha\le1\), keeping just
coefficients at \(2y\le2T\), gives
\[
 \sum_{y\le T}|A_y(\lambda)-2^{-3m}A_y|^2
   \le \exp(8\pi T/N)(18432)^2 2^{2m}T^2
   <2^{2m+31}T^2 .
\]
Here the counts at any other heights in the sum
mean the same oriented representation counts, with
no use of a divisor formula there. The damping
cost is \(\exp(\pi/2)<5\). On the sampled interval
the error threshold in (1) exceeds
\(T2^{-3m-c_0-5}\). At most \(2^{8m+41+2c_0}\)
heights can fail for one label.

The [joint sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
has \((1-r)\delta {T'}^2/(3Dq_{\rm row})\) choices
with wheel density \(\delta>1/8\). At one height
the orientation fixes a single root modulo \(D\).
Before wheel exclusions there are \(T'/(Dq_{\rm row})\)
possible address lifts. Thus every height has mass at
most
\[
               \frac3{(1-r)\delta T'}<\frac{64}{T}.
\]
Multiplying the failure count by this bound, by
\(2^{3m}\) labels and by \(386<2^9\) proves (1).
The union bound needs only the individual joint
draw laws. It allows dependence among the heights,
the root choices and the subsequent requests.

## How many distinct inputs and outputs occur?

On (1) every triple receives more than
\(2^{K-3m-6}\) integer terms. To control repeated
height pairs, at one split \(R+3R'=2y\) the two
oriented sums of squares give at most
\(\tau(R)\tau(R')\) terms. Each radius projection
on the set of splits is injective. Cauchy and the
[divisor moments](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpaired.md)
bound the sum of squares of these multiplicities by
\[
 \sum_{u\le2T}\tau(u)^4
  \le\sum_{u\le2T}d_{16}(u)
  \le2T(1+\log(2T))^{15}<2^{K+406}.
\]
Consequently each triple contains more than
\(2^{K-6m-418}\) distinct exact height pairs by
Cauchy. For the low \(n\) alone, summing the two
other labels first gives more than \(2^{K-2m-418}\)
distinct height pairs in every class.

At a fixed occupied split and triple, the allowed
terms are a Cartesian product of the two prescribed
address classes. In either factor \(R,W\) recover
the [oriented square](quadratic_line_radius_strip_singular_grid_cmspinoddeisedge.md),
so equal \(R,W\) recover the pair up to the common
sign fixed by orientation. Each input Laurent
polynomial has distinct powers, also after the
second dilation by \(-3\). Their product has a
unique lowest term and survives modulo two at this
split. Summing splits and folding addresses can
still cancel the result.

One can also count distinct **integer output**
addresses before parity. Let \(a_y(x)\) be the
total multiplicity at \(x,y\), summing the labels.
The [ideal identity](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
gives \(a_y(x)\le\tau_F(I)\) for
\(I=(x+y\sqrt2)\) in \(F=\mathbb Q(\sqrt2)\).
Its norm is \(0<\mathrm NI\le2T^2\). For a fixed
ideal the positive first embedding and negative
second restrict generators to powers of
\((1+\sqrt2)^2\) times any one such generator.
Write \(y=\sqrt{\mathrm NI/2}\cosh u\).
The possible \(u\) have spacing \(2\log(1+\sqrt2)\).
On each side of zero the height window has angular
width at most \(\operatorname{arcosh}(1/r)<
3\log(1+\sqrt2)\), since
\(\cosh(v+w)\ge\cosh v\cosh w\) for \(v,w\ge0\).
Thus there are at most four generators per ideal.

Sum over the admitted heights and all their outputs.
The ideal divisor square is at most \(d_{4,F}(I)\)
by the prime-power inequality. Grouping by norm,
a rational prime contributes at most two prime
ideals, giving coefficientwise domination by
\(d_8\) on integers. Hence
\[
 \sum_{y,x}a_y(x)^2
 \le4\sum_{\mathrm NI\le2T^2}d_{4,F}(I)
 \le4\sum_{u\le2T^2}d_8(u)
 \le8T^2(1+\log(2T^2))^7<2^{2K+199}.
\]
The maximum height mass and the 386 draws bound
the expected sum of these row moments by \(2^{K+214}\).
Markov gives a total below \(2^{K+470}\), except
with additional probability below \(2^{-256}\).
On this one event and (1), Cauchy gives more than
\(2^{K-6m-482}\) distinct integer \(x\) in **every**
triple at every start. This count permits even
multiplicities at each \(x\).

## Extension to the actual low address and the entire odd wheel

For the next test, impose the full odd output congruence
and the first \(m\) address bits of the **actual** root.
Also specify any \(h\) low bits of each of \(n,e\),
where \(0\le h\le m\) and \(1\le m\le111490646-3\).
Write \(b_*=m+2h\) for the number of binary conditions.
The use of the actual root saves a factor \(2^m\) in
the failure estimate. The required low address is a
function of the height, so it can go inside the weight.

Indeed put \(y_z=Q(z)/2\) on oriented inputs. There
is a unique \(x_*=1\bmod4\) modulo \(2^{m+2}\) with
\[
           x_*^2=1+2y_z^2-D\bmod2^{m+3}.
\]
The right side is one modulo eight. Starting with
one modulo four, switching the next bit of the root
switches the next bit of its square one place higher.
This proves existence and uniqueness by induction.
The right side depends only on \(Q\bmod2^{m+2}\),
since a change of \(2^{m+1}\) in \(y_z\) preserves
\(2y_z^2\bmod2^{m+3}\). Write
\(g_*(Q)=(x_*-1)/4\bmod2^m\). At \(Q=2y\) this is
the required low output at the root and all lifts.
At a fixed dyadic value of \(Q\), the event
\[
      E_\nu=\{(n,e)=\nu\bmod2^h,\quad
                          g=g_*(Q)\bmod2^m\}
\]
has exact fraction \(2^{-b_*}\) by the oriented chart.

### Removing the singular odd lifts

Call \(z\) primitive at \(M\) if for each \(p\mid M\)
at least one of its four coordinates is a unit at
\(p\). At a sampled height its exact primitive count
\(A_y^{\rm pr}\) satisfies
\[
              A_y^{\rm pr}>\tfrac34 A_y>T/64 .
\]
In fact a common factor \(p\) requires \(p^2\mid y\).
Dividing it out and restoring the oriented signs
gives exactly \(A_{y/p^2}\) such terms. Their fraction
is \(\sigma_1(v/p^2)/\sigma_1(v)\le1/p^2\), as each
divisor of \(v/p^2\) gives a divisor of \(v\) on
multiplication by \(p^2\). The union costs at most
\(\sum_{j\ge5}j^{-2}<1/4\).

For a primitive \(z_0\bmod M\) let \(r_0=Q(z_0)\bmod M\)
and let \(C_{r_0}\) be the number of primitive vectors
with that residue of \(Q\). Then
\[
 C_{r_0}=\prod_{p\mid M}
 \begin{cases}
 p^3-p,&p\nmid r_0,\\
 p^3+p^2-p-1,&p\mid r_0
 \end{cases}
 \qquad <2^{16}M^3 .                                     \tag{3}
\]
For a nonzero additive frequency modulo \(p\), the
four complete quadratic sums multiply to \(p^2\),
since the two coefficients one and three each occur
twice and the square of the basic Gauss sum is
\(({-1}/p)p\). Orthogonality gives \(p^3-p\) off
zero, \(p^3+p^2-p\) at zero, where the zero vector
must be removed. The product of the upper ratios
\(1+1/p\) is bounded by
\(\prod_{j=2}^{65536}(1-1/j)^{-1}=2^{16}\).
Every primitive vector has a nonzero derivative of
\(Q\) at \(p\), since \(p\ge5\). Thus each lift
of the prescribed \(Q\) by one digit has exactly
\(p^3\) lifts of the vector. This uniformity explains
the primitive restriction in (3).

### One estimate for all odd input classes

Let \(A_y(z_0,\nu)\) count exact matches with
\(z=z_0\bmod M\) and \(E_\nu\). For all 386 starts,
every primitive \(z_0\) with \(Q(z_0)=2y\bmod M\)
and every \(\nu\), the estimate is
\[
 \left|A_y(z_0,\nu)-\frac{2^{-b_*}A_y^{\rm pr}}{C_{2y}}\right|
 \le 2^{-c_0}\frac{2^{-b_*}A_y^{\rm pr}}{C_{2y}}
                                                               \tag{4}
\]
outside probability
\[
                  < 2^{8m+2h+90+2c_0-K}M^{10}.
\]
For this claim center by using
\[
 w(z)=1_{\rm oriented}\left(
      1_{z=z_0\bmod M}1_{E_\nu}
     -\frac{2^{-b_*}}{C_{r_0}}\,
          1_{\gcd(a,b,c,d,M)=1}
          1_{Q=r_0\bmod M}\right).
\]
The primitive indicator here refers only to primes
dividing \(M\). Its role in the second term is to
average over exactly the classes in (3).

The coordinate period is now \(B=M2^{m+2}\).
For every rational phase, condition on \(Q\) modulo
the dyadic part of \(L=\operatorname{lcm}(B,q)\),
on \(Q\) modulo the full power in \(L\) of each
\(p\mid M\), and on the coordinates at all other
primes of \(L\). The two terms sum equally by the
dyadic count and the equal primitive lift counts.
Thus \(C(0)=0\) again. Their absolute means before
subtraction are each \(2^{-6-b_*}/M^4\) by CRT,
so \(\mu\le2^{-5-b_*}/M^4\).

Bound (2) still applies. For each prime dividing
both \(B\) and \(R_0=q/s\), the valuation in \(s\)
equals its full valuation in \(B\). Consequently
\(\gcd(B^2/s,R_0)\le s\) for this period as well.
The Gaussian bound \(144\mu N B^4\) is now at most
\(18432\,2^{4m-b_*}T\). Parseval gives an upper
of \(2^{8m-2b_*+31}T^2\) for the squared errors
at the heights with \(2y=r_0\bmod M\). At such
sampled heights the threshold in (4) exceeds
\(T2^{-b_*-c_0-22}/M^3\) by (3). There are fewer
than \(2^{8m+75+2c_0}M^6\) bad heights per choice.
Allow \(M^4\) vectors, \(2^{2h}\) binary choices,
the same maximum height mass and all 386 starts.
This proves (4) without a further union over roots.

### Actual address coverage

The number \(U\) of odd vectors satisfying both
\(Q=2y\) and \(W-3W'=2x_0\bmod M\) is the raw
[local conic count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections.md).
For every field component of order \(P\) it has
a factor \(P-\chi_P(-3)\ge P-1\), as the prescribed
norm is a unit on the wheel. Thus \(U\ge M^2\delta>
M^2/8\). Every one of these vectors is primitive,
since a zero vector at any wheel prime would make
the norm zero there. Summing (4) gives a relative
error at most \(2^{-c_0}\) around
\[
                    2^{-b_*} A_y^{\rm pr} U/C_{2y}
\]
for every \(\nu\). In particular there are more than
\(2^{K-b_*-26}/M\) integer pairs at each such \(\nu\)
with the **joint** output condition
\[
                            x=x_0\bmod M2^{m+2}.
\]
The preceding moment bounds give more than
\(2^{K-2b_*-458}/M^2\) distinct height pairs and,
with the same additional \(2^{-256}\) allowance,
more than \(2^{K-2b_*-522}/M^2\) distinct integer
addresses at each \(\nu\).

For either of the following choices, taking
\(c_0=3000000\) bounds the failure in (4) by
\(2^{-13626}\), since \(M<2^{47693}\).

* With \(m=20000000,\ h=0\), every row has more
  than \(2^{126394738}\) distinct integer addresses
  matching the whole odd wheel and the first
  20 million required binary address digits, on
  also imposing the output moment event.
* With \(m=h=16000000\), more than \(2^{70394738}\)
  such distinct addresses occur **per input class**
  at 16 million specified bits each of \(n,e\)
  and 16 million required bits of \(g\).

In the second case (4) also covers each locally
matched odd section separately. Each such section
has a realizing \(z_0\) by definition, and (4)
gives more than \(2^{K-b_*-23}/M^3\) terms for
that vector. At any occupied exact split the
specified odd input exponents and \(h=m\) binary
conditions again select a Cartesian product of
the two input lists. Its lowest Laurent term
survives modulo two before summing splits or
folding. This strengthens the earlier witness
below the height cutoff to one at the exact
requested height for these shorter binary prefixes.

To use both bounds at once, add the two failure
estimates and charge the output moment event once.
The initial cyclic period in \(g\) is
\(M2^{166442935}\), so the first result still
leaves 146,442,935 binary address digits to match.
The integer counts give no lower bound on the
number of odd coefficients in the final sum.

## Cost and remaining question

At 512 bits even one operation per occupied low
height class would take more than \(2^{462}\)
seconds per row at \(10^{15}\) operations per second.
Visiting every triple would take over \(2^{1486}\)
seconds. The [404-call plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
allows 38,646–43,595 seconds per call including the
inputs, localization and validation, after reserving
time for proof and independent replay.

These bounds price explicit visits. An implicit
recurrence could combine classes. The remaining
test is whether the sum **after** the odd and full
dyadic address constraints and binary cancellation
admits such an evaluation. No runtime improvement
or change to the discovery projection follows from
integer equidistribution.
