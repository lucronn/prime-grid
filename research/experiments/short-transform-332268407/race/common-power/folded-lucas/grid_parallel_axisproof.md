# Can filters on both axes isolate a dense set of primes?

Allow simultaneous, independently chosen arithmetic screens on every row,
column and line with a primitive integer normal whose coordinates
have magnitude at most \(2^{512}\). On the wide grid below,
even \(2^{128}\) probes of depth
512 **per line** give at most **0.05513%** chance of a prime in 14
uniform draws from the survivors. This includes probes using both u and
v separately. The bound controls the density of the surviving set.
A ranking that assigns different sampling weights inside that set
requires its own analysis.

The [original product grid](grid_parallel_traces.md) has
\(1024^2=1,048,576\) distinct labels. Its signed-cycle snapshot retained
134,733. The proof here uses a separate grid with
\(2^{162950667}\) distinct labels. The [replay](grid_parallel_axisproof.py)
checks its inequalities by interval arithmetic and runs complete
arithmetic tests on 2,048 reduced labels.

## The wide grid

Set
\[
 \begin{aligned}
 m&=166096410,\quad W=2^m,\quad A=3145728,\quad B=162950672,\\
 X&=2^{A-4}=2^{3145724},\quad Y=2^{B-A-1}=2^{159804943},\\
 u&=2^A+3+6x,\quad v=2^B+3+6y,\quad n=1+Wuv,\\
 0&\le x<X,\quad 0\le y<Y .
 \end{aligned}
\]
The axes satisfy \(u,v\equiv1\bmod6\). We have
\(u<(11/8)2^A,\ v<(9/8)2^B\), so \(uv<W\), and
\(2^{332192810}<n<2^{332192811}\). Every label has 100,000,001
decimal digits. Since \(uY<(11/16)2^B<v_{\min}\), consecutive rows
occupy disjoint intervals. All \(XY\) positions give distinct numbers.
As \(n\equiv17\bmod24\), Euler's criterion and Proth's theorem give
\[
 n\text{ prime}\quad\Longleftrightarrow\quad
 3^{(n-1)/2}=-1\bmod n .
\]

## What a line may test

Take \(R=512,\ J=2^R\). Use all integer directions with
\(\gcd(a,b)=1,\ \max(|a|,|b|)\le J\). A line \(ax+by=l\)
equivalently satisfies \(au+bv=C\). Give each line its own nonzero
integer \(G_l\) with \(\log_2 |G_l|\le2^D,\ 0\le D\le2300000\).
Set \(Z=D+2R+70,\ z=2^Z\). Grant free screening through z.

A position must survive if it avoids the primes through z and is
coprime to every \(G_l\) on its lines. We also allow up to \(2^D\)
exceptional whole lines per direction below. The screens may use a
different program on every line. They may intersect all their
survivor sets. Each draw is uniform on the resulting positions. The
same bound allows changes between draws if it holds conditionally
after every earlier outcome.

### Reduction along a tilted line

For \(ab\ne0\), put \(r=Wa u\). Modulo n,
\[
 r^2=WC r+Wab,\qquad u=r/(Wa),\quad v=(WC-r)/(Wb).
\]
The denominators are units after screening. The polynomial for r is
irreducible over the rationals. Its discriminant, up to a rational
square, is \((2^{m/2-1}C)^2+ab\). Since \(v>Ju\), C is nonzero.
The nonzero shift \(|ab|\le2^{2R}\) is smaller than either neighboring
square gap, and the discriminant is positive.

Work in this quadratic field. A value is \((f+gr)/d\) with integer
components and \(d\ne0\). Its numerator times its conjugate is
\[
 Q=f^2+WCfg-Wabg^2.
\]
This identity also holds modulo each label on the line. If the
numerator is nonzero in the field, \(Q\ne0\). Any prime dividing n
that makes this value noninvertible divides \(dQ\). For a row with
fixed u, use \(v=-1/(Wu)\). For a column with fixed v, use
\(u=-1/(Wv)\). These rational substitutions use \(g=0,\ Q=f^2\).
Both indices x and y are available by subtracting their offsets and
dividing by 6.

For a screen that rejects on a proper gcd, multiply the nonzero
denominators and norms of all guards and gcd operands into \(G_l\).
Zero values give gcd n. Following the generic arithmetic over the
field, any position avoiding \(G_l\) sees the same zero and unit
decisions and cannot supply a proper gcd. Charge equality differences
and inversion guards before cancellation. An attempted inversion of
zero must use its failure branch. This handles lines where some
specialization vanishes identically, including exceptional rows.
If control also uses other label data, cover every possible selected
probe under the same aggregate budget. These gates use residue
arithmetic. Reading digits or performing arbitrary integer division
needs separate coverage.

For a concrete budget, give all input triples components of at most
\(2^{29}\) bits. This covers u, v, x, y, \(WC\), \(Wab\) and the
substitution constants since \(m+B+R+4<2^{29}\). For previous maximum
width w, addition, subtraction, multiplication or inversion gives
width at most \(2w+2^{29}+2\). Indeed multiply using the displayed
rule for \(r^2\) or invert using
\(d(f+WCg-gr)/Q\). Thus depth s gives width below \(2^{s+31}\).
Charging \(dQ\) takes fewer than \(2^{s+33}\) bits per probe. A total
of \(2^j\) probes including guards fits \(D=s+j+33\).

### Unit checks and exceptional rows

If a test rejects even on gcd n, a zero specialization can remove a
whole line. For a fixed polynomial F, clear denominators in
\(F(u,-1/(Wu))\) by multiplying by \((Wu)^{\deg_v F}\). Unless
identically zero, the resulting polynomial has degree at most
\(\deg_u F+\deg_v F\). Each exceptional line needs a root with
\(u\ne0\). One root determines \(C=au-b/(Wu)\) uniquely in a fixed
direction. This includes each constant-u row and each constant-v
column. Consequently a fixed catalog with degree sum at most \(2^D\)
loses at most \(2^D\) lines per direction, even when the selected
tests vary. The same reasoning applies to cleared rational numerators
and guards. An identically zero restriction, or arbitrary line-specific
unit tests, needs a separate reason to limit exceptional lines.
The proper-gcd case above needs no such degree argument.

### An explicit two-axis family with no exceptional lines

On each line and for each \(1\le\lambda,t\le2^{512}\), choose any
positive odd \(e<2^k\), \(k\ge3\). Use the base
\[
 a_* = 3^e (u+\lambda v)^2
\]
and require \(\gcd(a_*^{2t}-1,n)=1\). At primes
\(0<u+\lambda v<n\), so \(a_*\) is a nonsquare. Its order has
two-part \(2^m\), making every check necessary at primes. These are
the vanishing [signed traces](grid_parallel_traces.md#an-exact-rejection-signal)
for these bases.

In a tilted line's real field there is an embedding with
\(|u|\ge |C|/(2|a|)\), since the two u roots sum to \(C/a\).
Here \(|C|\ge v-Ju>2^{B-1}\), and \(v=-1/(Wu)\) at that embedding.
Consequently \(|u+\lambda v|>1\). On a fixed-u row or fixed-v
column the same inequality holds directly at its rational
substitution. Thus \(a_*^{2t}-1\) never vanishes in these fields.

Balanced products form \(3^e\) at depth at most k and the power
\(2t\) in at most 513 further layers after forming the base.
The final difference has depth at most \(k+515\). The \(2^{1024}\)
probes per line therefore fit \(D=k+1572\). The line and probe may
each affect the exponent without increasing the count.

## Counting surviving positions

**All lines together.** Along a line of h positions, the integer
parameter runs consecutively and moves the indices by \((b,-a)\).
For each prime \(p>z\) the label is a quadratic in that parameter
with nonzero leading coefficient \(-36Wab\bmod p\) when tilted.
On an axis it is linear or the constant 1 modulo p. Thus each p
dividing \(G_l\) strikes at most \(2(h/p+1)\) positions. There are
at most \(2^D\) such primes. Each direction partitions the grid into
at most \(2JY\) lines since \(X\le Y\), and there are at most
\(9J^2\) directions. Every line has at most Y positions. The union
of all late strikes plus the possible exceptional whole lines
therefore has fraction at most
\[
 18J^2 2^D/z +36J^3 2^D/X +9J^2 2^D/X < 2^{-64}.
\]
Indeed \(Z=D+2R+70,\ \log_2 X>D+3R+70\) and \(18+36+9<64\).

**Small primes.** On row u the primes 2, 3 and those dividing u
never strike. Every other prime removes one y residue. Put
\[
 F_u=\prod_{p\mid u,\ p\le z}(1-1/p)^{-1},\quad
 U=e^\gamma(\log z+0.2/\log z),\quad \mu=\log(U/3).
\]
By the explicit Mertens bound and odd Bonferroni truncation through
69, the surviving row fraction before the late strikes is at least
\[
 3F_u/U-\mu^{70}/70!-70\,2^{69Z}/Y .
\]
The order-70 elementary symmetric sum of the relevant reciprocals
is at most \(\mu^{70}/70!\). Each squarefree intersection incurs
rounding error at most one by the Chinese remainder theorem and
there are at most \(70z^{69}\) terms. Since \(F_u\ge1\), the total
survivor count is at least \(Y\rho\sum_u F_u\), where
\[
 \rho=3/U-\mu^{70}/70!-70\,2^{69Z}/Y-2^{-64}.
\]

**Primes.** Row u is a reduced progression of step \(q=6Wu\).
Brun–Titchmarsh on an interval of length \(qY\) gives at most
\[
 \frac{6Y}{\log Y}\prod_{p\mid u}(1-1/p)^{-1}
 \le \frac{6Y}{\log Y}F_u(1+2^{-128})
\]
primes. Indeed there are fewer than \(A+1\) distinct prime factors
above z, each contributing at most \(1/z\) to the log of the omitted
product. The same \(F_u\) as in the survivor count covers even rows
with many small prime factors.
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11) ·
[Montgomery and Vaughan](https://doi.org/10.1112/S0025579300004708)

Summing over rows and dividing gives the one-draw bound
\(p=6(1+2^{-128})/(\rho\log Y)\). For r draws the bound is
\(1-(1-p)^r\) by conditional multiplication. All logarithms in the
sieve and prime counts are natural.

| Simultaneous screens on all lines | D | Upper chance in 14 draws | Necessary draws for 50% |
|---|---:|---:|---:|
| \(2^{128}\) probes at depth 512 | 673 | 0.05513% | 17,598 |
| \(2^{128}\) probes at depth 3,019 | 3,180 | 0.1333% | 7,276 |
| Two-axis traces, k = 512 | 2,084 | 0.09913% | 9,785 |
| Two-axis traces, k = 1,000,000 | 1,001,572 | 27.13% | 31 |

The 14-draw upper bound passes one half between \(D=2165958\)
and \(2165959\). This gives a necessary budget for this model.
Whether any filter near it can attain such density remains open.

## Reduced replay

At \(m=28,\ A=8,\ B=16\) the 16 by 128 grid had 2,048 distinct
labels and 201 primes. FLINT primality and the Proth test agreed
everywhere. Eight directions gave 1,286 lines. Taking
\(e=1+2(C\bmod4)\), \(1\le\lambda\le3,\ 1\le t\le4\) gave
196,608 checks of the specialized residue and the divisibility of its
norm by the direct gcd. All passed. Two deliberately vanishing
polynomials identified one exceptional row and one exceptional
diagonal. Screening through 256 retained 664 positions. The probes
removed 22 more, all composite. These counts describe the reduced
grid only.

~~~sh
rtk proxy nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_parallel_axisproof.py
~~~
