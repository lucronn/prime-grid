# Eliminating the reciprocal-trace resultant by repeated halving

The two [shifted coefficient queries](grid_igusa_code.md) have a common
circuit with **\(2r-2\) products** in the cyclic ring, counting Frobenius
and its binary linear combinations separately. The auxiliary variable
\(Y\) disappears. The remaining task is to extract one coefficient of
the circuit without expanding it. At prize size the expanded output
still needs more than \(2^{166096339}\) nonzero terms. [Replay](grid_code_resultant.py)

## Circuit

Take \(D\ge5\) odd, \(q=2^D,\ N=q-1,\ K=(q-2)/3,\ 2\le r\le D-2\).
Work in \(\mathbf F_2[X]/(X^N-1)\). Write
\[
 T(x)=\sum_{i=0}^{D-1}x^{2^i},\qquad H(x)=\sum_{i=0}^{(D-1)/2}x^{4^i},
 \qquad \sqrt x=x^{q/2}.
\]
In this ring \(x^q=x\), hence \(H(x)^2+H(x)=x+T(x)\).
Initialize \(s_2=v_2=\sqrt X,\ G_2=1\). For \(j=2,\dots,r-1\) set
\[
 G_{j+1}=G_j(1+T(s_j)),\qquad
 s_{j+1}=\sqrt{s_j}\,H(v_j),\qquad
 v_{j+1}=s_{j+1}+\sqrt{s_j}.
\]
At the end put
\[
 B=G_r T(s_r),\quad d=(r+1\bmod 2)+T(v_r H(s_r)),\qquad
 F_3=Bd,\qquad F_1=B+F_3.
\]
For \(c=1,3\) the shifted resultant in the original query satisfies
\[
 [Y^{2^r-1}](1+Y)^{c2^{r-2}-1}
 \prod_{T(u)=1}(1+Y T(X/u))=F_c(X).
\]
Thus the requested bits are \([X^K]F_c\).

For the product count, the first guard update is linear. The later
ones use \(r-3\) products when \(r\ge3\). The state takes \(r-2\)
products. The end uses three, including the final trace input.
For \(r=2\) the guard stays one and only two products are needed.
The trace and half-trace are short circuits in rotations of the
coefficient indices \(k\mapsto 2^i k\bmod N\). For example, a partial
sum of \(2h\) terms of the half-trace is a partial sum of \(h\) terms
plus its \(4^h\)-th power. This gives \(O(r\log D)\) rotations and
additions. The size of one ring element remains the obstacle.

## Reading the valuation

Evaluate at any \(a\in\mathbf F_q^\times\). Define
\[
 w(a)=\#\{u:T(u)=T(a/u)=1\},\qquad
 E:\ y^2+xy=x^3+a^2.
\]
Here and below curve points are over the algebraic closure unless
rationality is specified. At nonzero abscissa \(x\) there are two
rational points precisely if \(T(x)=T(a/x)\). There are \(w(a)\)
abscissas where both traces are one, and \(w(a)-1\) where both vanish.
Including \(O\) and \(J=(0,a)\) gives \(\#E(\mathbf F_q)=4w(a)\).
The original product at \(a\) is \((1+Y)^{w(a)}\). Its shifted
coefficient is one exactly for \(4w(a)=-c2^r\bmod 2^{r+2}\), by the
binary binomial rule.

The unique nonidentity geometric point of order two is \(J\), so
each geometric \(2\)-power torsion subgroup is cyclic. For a point \(P\)
with abscissa \(x\ne0\) put \(\lambda(P)=x+y(P)/x\). Doubling gives
\[
 x(2P)=\lambda(P)^2+\lambda(P)=(x+a/x)^2,\qquad
 y(2P)=x^2+(1+\lambda(P))x(2P).
\]
Start with a rational point \(P_2\) at \(s_2=\sqrt a\). Both choices
double to \(J\). At an active stage \(j\), \(s_j=x(P_j)\) with \(P_j\)
of order \(2^j\), \(v_j=a/s_j\), and \(T(v_j)=T(s_j)\).
A half of \(P_j\) has abscissa \(\sqrt{s_j}\,Z\), where
\(Z^2+Z=v_j\). Thus a rational half exists exactly when \(T(s_j)=0\).
Indeed a rational root gives a rational abscissa. Frobenius cannot
negate the point since it fixes its double of order at least four.
The two abscissas have product \(a\) and sum \(\sqrt{s_j}\). Taking
\(Z=H(v_j)\) gives the next circuit state. Choose the sign so that
\(2P_{j+1}=P_j\).

Consequently \(B(a)=1\) precisely when \(v_2(\#E(\mathbf F_q))=r\),
where \(v_2\) here means the integer valuation. When a stage fails,
all later guards vanish.

## Reading the next bit over the base field

Suppose \(B(a)=1\), and abbreviate
\[
 A=P_r,\quad R=P_2,\quad s=s_r,\quad v=v_r,\quad t=\sqrt s .
\]
Choose \(P\) with \(4P=A\), so that \(2^rP=R\).
Write \(4w(a)=-c2^r\bmod 2^{r+2}\) with \(c=1,3\).
The \(q\)-power Frobenius \(\pi\) acts on the cyclic group generated
by \(P\) as an odd scalar. Its characteristic equation is
\(\pi^2-(q+1-4w(a))\pi+q=0\). Since \(2^{r+2}\mid q\), the scalar
is \(1+c2^r\bmod 2^{r+2}\). Therefore \(\pi P=P+R\) for \(c=1\)
and \(\pi P=P-R\) for \(c=3\).

For any point \(Q\) the rational-function identity
\[
 \lambda(Q+R)=\lambda(R)+\frac{a}{(x(Q)+\sqrt a)^2}
\]
follows by applying \(u\mapsto u^2+u\) to both sides. The images
are \(x(2Q+J)=a/x(2Q)\), since translation by \(J\) exchanges
\(x\) and \(a/x\) by the addition law. The difference is constant
zero or one in the function field, and vanishes at \(Q=O\).
Negating \(R\) adds one to \(\lambda(R)\).

Write \(U=2P,\ u=x(U)\). Let \(T_i(x)=\sum_{j<i}x^{2^j}\) starting
at \(j=0\), also when \(x\) lies outside \(\mathbf F_q\).
Now \(T_D(u)=\lambda(P)^q+\lambda(P)\). The doubling formulas give
\[
 \lambda(P)+\frac{a}{(x(P)+\sqrt a)^2}
 =\frac{y(U)+a}{u}=\frac{y(A)}{s}+1+\frac{u^2}{s}+t .
\]
Combining with Frobenius and writing \(\delta=(c-1)/2\) gives
\[
 \delta=T_D(u)+u^2/s+1+t+\lambda(R)+y(A)/s .
\]
Put \(Z=u/t\), so \(Z^2+Z=v\). Since \(T(t)=1\),
\[
 T_D(u)+u^2/s=v+\Phi,\qquad
 \Phi=\sum_{0\le j<i<D}t^{2^i}v^{2^j}.
\]
The extension elements have disappeared. Applying the absolute
trace preserves \(\delta\) since \(D\) is odd. In the last two terms
the doubling formulas telescope to
\[
 \lambda(R)+y(A)/s
 =s_2+\sum_{j=3}^r(1+s_j+H(v_{j-1})^2).
\]
Their trace is \(r-1\bmod2\), as \(T(s_r)=1\) and all earlier
\(s_j,v_j\) have trace zero. Also \(T(1+t)=0,\ T(v)=1\).
Thus \(\delta=r+T(\Phi)\) in the binary field. Each gap \(i-j=k\)
in \(\Phi\) gives \(D-k\) copies of \(T(vt^{2^k})\), leaving the
positive even gaps. Hence
\[
 T(\Phi)=T(v(H(t)+t))=T(v(H(s)+1)).
\]
This proves \(\delta=d(a)\), and equality of the polynomials follows
by evaluation at all \(N\) distinct roots of \(X^N-1\).

## Checks and scale

Literal cyclic multiplication recovered all 84 bits for odd degrees
5 through 15, including 19 ones. The replay checks against both
integer convolution of the trace table and the independent
[divisor-pair formula](grid_igusa_witt.md#from-class-numbers-to-the-filter).
All 7,272 individual evaluations through degree 9 agreed. At degree
15 and precision 7 the two output supports had 16,148 and 16,556
terms, matching the earlier direct transform.

For \(D=332192839,\ r=166096393\), the circuit uses 332,192,784
cyclic products. The [support bound](grid_igusa_code.md#why-explicit-expansion-fails-at-both-ends)
applies to the very same \(F_c\). The product count gives the size of
a symbolic recipe. Computing the two isolated prize-size bits remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_code_resultant.py
~~~
