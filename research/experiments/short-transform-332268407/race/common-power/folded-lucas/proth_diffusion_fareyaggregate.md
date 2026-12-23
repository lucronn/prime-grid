# An exact sum over groups of \(2^{55\,365\,477}\) slope classes

The [full Fourier calculation](proth_diffusion_fareycoset.md)
can be grouped again at just **110,730,955 low slope bits**.
At each group, two continued-fraction lines and two quadratic
lifts per line suffice. Each surviving progression either returns
a whole arithmetic progression of labels or reduces to solving a
small Pell equation. The latter step uses factorizations of
integers below \(2^{132}\) even at prize size. The procedure
accounts for all collisions between central divisors.

The complete scan still has \(2^{110\,730\,955}\) groups.
This extends the [divisor-strip method](proth_eta_strips.md)
to a positive definite norm, square labels and triangular weights.
The [earlier polynomial lattice](proth_eta_quarter.md) has a
smaller asymptotic seed exponent on its divisor problem.
[Integer replay and controls](proth_diffusion_fareyaggregate.py)

## One seed on the norm circle

Use \(u=166\,096\,403,\ N=2^{u-1},\ s=3073+6i,\ 0\le i<2^{26}\)
and write \(s_{\max}=402\,656\,251\).
Keep only \(j>0\), absorbing the two signs of \(j\) and the factor
one half in the [slope identity](proth_diffusion_fareycoset.md).
Orient the first coordinate by \(X=1\bmod4\). Set \(X=1+4z\).
The target and weight become
\[
 \begin{aligned}
 X^2+232j^2&=1+232N^2s^2,\\
 G(z,j)=2z^2+z+29j^2&=29N^2s^2,\\
 W&=(2^{27}N-|a|)(2^{29}N-j),\quad
       |a|=\lfloor(|X|+1)/58\rfloor .
 \end{aligned}
\]
Require \(2^H\nmid j\), with \(1\le H\le u-1\).
This includes the two proposed depths 39 and 60 as well as the
full screen \(H=u-1\).

Put
\[
 k=\left\lceil\frac{2(u-1)+2\,\mathrm{bitlength}(s_{\max})+3}{3}\right\rceil,
 \quad T=2^k,\quad Y=Ns_{\max}/T .
\]
Here \(T\mid N\) and \(8Y^2<T\). A seed \(j_0\bmod T\) determines
\(z_0\bmod T\) from \(G(z_0,j_0)=0\bmod T\), since \(2z^2+z\)
permutes residues by its odd difference quotient. The slope
\(c=j_0/(1+4z_0)\bmod T\) is a bijective reindexing of these
seeds. Indeed subtracting the two norm equations shows that
\(z_0-z_0'\) is divisible by every power of two dividing
\(j_0-j_0'\), so \(c-c'\) has the same valuation as \(j_0-j_0'\)
up to this modulus. The earlier final slopes have modulus
\(2^{u+29}\), giving the stated group size.

## Two lines, then at most four progressions

Using least nonnegative representatives write \(z=z_0+Tx,\ j=j_0+Ty\).
Every answer lies in \(-4Y\le x<4Y,\ 0\le y<Y\), since
\(|X|<16Ns\) and \(0<j<Ns\) away from the known point.
Expanding \(G\) modulo \(T^2\) gives the line
\[
 x=C+dy\bmod T,\quad
 C=-\frac{G(z_0,j_0)/T}{1+4z_0},\qquad
 d=-\frac{58j_0}{1+4z_0}\bmod T .
\]
Use the last convergent \(r/q\) of \(d/T\) with \(q\le Y\),
including the exact fraction when it fits. Put \(w=qd-rT\).
Then \(|w|Y<T\) by the next denominator, or \(w=0\).
On the rectangle, \(qx-wy\) varies by less than
\(8Yq+|w|Y<2T\). Thus there are at most two possible integers
\(l\) in \(qx-wy=qC+lT\). On each line the required congruence
is \(ry=l\bmod q\). It leaves one progression of direction
\((w,q)\), clipped by the rectangle.

Starting at \((z,j)\) on such a line, test
\[
 \frac{G(z+Tw t,j+Tq t)}{T^2}
   =(2w^2+29q^2)t^2+\frac{(1+4z)w+58jq}{T}t+
        \frac{G(z,j)}{T^2}=0\bmod (N/T)^2 .
\]
All coefficients are integral by the line equation and its
direction. Remove the common power of two with the modulus,
then use the [quadratic root progressions](proth_eta_strips.py).
An odd linear coefficient gives simple lifts. Otherwise the leading
coefficient must be odd for any surviving roots, and completing the
square gives at most two progressions after accounting for the
valuation of the square. In either case a root stride \(h\) satisfies
\((N/T)^2\mid (2w^2+29q^2)h^2\), by the explicit strides.
Since \(d\) is even and \(q<T\), \(w=qd-rT\) is divisible by
\(2^{1+\nu_2(q)}\). Hence \(\nu_2(2w^2+29q^2)=2\nu_2(q)\).
Both \(Tqh\) and \(Twh\) are divisible by \(N\).

Each retained progression therefore has the form
\[
       z=z_*+NUt,\qquad j=j_*+NVt,\qquad 0\le t<m.
\]
The condition on \(2^H\mid j\) is constant throughout.
In particular all these lifts have the same slope modulo \(N\).
The construction imposes no uniqueness condition on the divisors
represented by those lifts.

## Square labels and the sign of the discriminant

Test a singleton by an ordinary square root. Otherwise
\(|U|<8s_{\max}\), \(0<V<s_{\max}\), and with \(X_*=1+4z_*\)
the only remaining equation is
\[
 \alpha t^2+\beta t+\gamma=29s^2,\quad
 \alpha=2U^2+29V^2,\quad
 \beta=(X_*U+58j_*V)/N,\quad
 \gamma=G(z_*,j_*)/N^2 .
\]
The coefficients are integral by the root progression.
Here \(\alpha<157s_{\max}^2\), \(\gamma<62s_{\max}^2\).
The discriminant obeys
\[
       2N^2\Delta=2N^2(\beta^2-4\alpha\gamma)
                =\alpha-29(X_*V-4j_*U)^2 .
\]
Since \(\alpha<2N^2\) it is nonpositive.

**Zero discriminant.** The last identity gives \(\alpha=29d^2\)
for positive integer \(d\). Then
\(\beta^2=4\cdot29d^2\gamma\), which forces \(58d\mid\beta\).
Thus \(s=|dt+\beta/(58d)|\).
Both this signed label and the signed \(a\) are affine in \(t\).
In detail \(X^2=1\bmod29\) identically, hence \(X\bmod29\) is
constant, and \(a=(\pm X-1)/58\) uses one fixed sign.
Split at the two sign changes and clip by the label interval.
Solving \(s=3073\bmod6\) leaves arithmetic progressions of indices
on which the weight is quadratic. Three ordinary power sums suffice
to aggregate it. The blocks also retain each label and its weight
implicitly.

**Negative discriminant.** Factor \(116\alpha=\sigma^2 D\) with
\(D\) squarefree. The remaining equation is
\[
            x^2-Dy^2=\Delta,\quad
            x=|2\alpha t+\beta|,\quad y=\sigma s .
\]
Here \(116\alpha<2^{73}\), \(-\Delta\le4\alpha\gamma<2^{132}\).
For \(D=1\) use factor pairs of \(-\Delta\). Otherwise \(D\ge5\).
Indeed \(U\) has higher 2-adic valuation than \(V\), so \(\alpha\)
has even valuation at two. At three, \(2U^2+29V^2\) is the
negative sum of their squares modulo three, so the valuation is
again even.

For each \(g^2\mid-\Delta\) put \(m_0=-\Delta/g^2\),
\(x'=x/g,\ y'=y/g\). For a primitive pair,
\(y'\) is a unit modulo \(m_0\) and \(r=x'/y'\bmod m_0\)
is a root of \(D\). Compute these roots locally from the
factorization and combine by CRT. Then \(z=(x'-ry')/m_0\)
is coprime to \(y'\) and
\[
 \left|\frac{\sqrt D-r}{m_0}-\frac z{y'}\right|
  =\frac1{y'(\sqrt D\,y'+x')}<\frac1{2y'^2}.
\]
By Legendre's criterion \(z/y'\) occurs among the convergents
through denominator \(\sigma s_{\max}/g\). Test the exact equation,
both signs of \(2\alpha t+\beta\), the index range and the label
progression. The work includes factoring, enumerating roots and
visiting the convergents. The bounds on these inputs depend only
on the label width.

## Two complete groups at the actual prize exponent

Take \(\epsilon=\pm1\). At \(4Ns=\epsilon\bmod31\) the point
\[
         X=(27-232\epsilon Ns)/31,\qquad
         j=(27Ns+\epsilon)/31,\qquad
         |a|=(4Ns-\epsilon)/31
\]
is integral with \(X=1\bmod4\) and \(j\) odd. Its slope modulo
\(T\) is \(\epsilon/27\). These are the two orientations for
\(31=29\cdot1^2+2\cdot1^2\).
The [slope determinant bound](proth_diffusion_fareycoset.md)
holds with \(T\) in place of \(N\). A different row of smaller
divisor \(d'\) at either signed slope would require
\(31d'\ge2T^2\), impossible since \(d'<2^{u+32}\).
Thus these progressions exhaust both groups, including all
central divisor possibilities.

In label indices the starts are 10 and 30 modulo 31, each with
2,164,802 terms. Their total weight, for the convention \(j>0\), is
\[
 \frac{169130802377449829565897968\,N^2
                 +5974853520\,N-4329604}{961}.
\]
The replay uses the three power sums directly at prize size.
The 4,329,604 incidences were all covered by the original sieve.
The general line solver also reproduced the two complete blocks
with the full 26-bit label range at \(u=127,512,1022\).

## Verification and cost

The replay checked 18,432 complete small seeds covering six
retained points, then 1,388 occupied seed queries and 1,401
weighted points against independent factorizations and divisor
lifts. Across 244 curved label tests the continued-fraction
method recovered all 246 direct solutions. These include
\(37t^2-12t+340=29s^2\), with three solutions in the test range.
The low-priority single-thread M4 replay took 0.4005 internal CPU
seconds, 0.58 elapsed and 52,985,856 peak resident bytes.
Pilots were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyaggregate.py
~~~
