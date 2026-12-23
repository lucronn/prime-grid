# One exceptional column when the exponent advances by four

Use the [seven-grid rotation](grid_seven_rotation.md) with
\(e=2m+3,\ \delta=\sqrt{-7}=3\bmod8\). Define
\[
 \alpha=(\delta-1)/2,\qquad
 \gamma=\alpha^2=-(3+\delta)/2,\qquad
 C=\chi(\alpha),\qquad a=\chi(\gamma)=C^2 .
\]
For **every positive even** \(k\) and \(m\ge3\),
\[
 \boxed{v\left(a^{-m-k}T_{m+k}+a^{-m}T_m+
                   [k=2\bmod4]C\right)=m.}                     \tag{1}
\]
Here \(\chi(t)=(1+W)^{\log_5 t}\), and \(v\) is order in \(W\).
The series \(T_m\) counts labels \(x=1\bmod4,\ 3\mid x\) with
\(n=2^e-7x^2>0\), weighted by \(\chi(-\delta x)\) and by
\(\tau(n)/2\bmod2\).

Take \(d\ge4\) a power of two. For \(k=2\bmod4\), compare the column
\(x=t\bmod4d\) at depth \(m\) with \(x=\gamma^k t\bmod4d\) at
\(m+k\). The exceptional column is
\[
                t=-\alpha^{2m+1}/\delta\bmod4d .
\]
At \(m=d-1\) every column except this one changes parity. From
\(m=d\) onward **only this column changes parity**. For example,
with \(d=8,\ m=8,\ k=2\), the exceptional starting label is
\(17\bmod32\), compared with \(1\bmod32\) at depth ten.
A column includes many labels. The theorem counts
prime-times-square matches.

[Replay](grid_seven_colors.py) · [Four-step rotation](grid_seven_rotation.md) ·
[Large comparisons](grid_seven_search.md)

## Two representations that remove the colors

Allow all odd signed \(x=1\bmod4\). For \(t=1,3\) let \(R_{t,m}\)
use weight \(\chi(-\delta x)\) and count positive representations
\[
                     n=y^2+t z^2,\qquad y\text{ odd}.
\]
Since \(n=1\bmod8\), \(4\mid z\). The two counts satisfy
\[
 T_m=R_{1,m}+R_{3,m}+[m=0,1\bmod4]\chi(-\delta x_m),            \tag{2}
\]
where \((x_m,y_m,0)\) is the unique signed solution on the axis,
with \(y_m=3x_m\bmod8\).

Indeed \(n\) is odd and prime to three. Let \(P_t\) count ideals
of norm \(n\) in the Gaussian or Eisenstein integers, respectively.
Both rings are principal. The count is zero if an inert prime has
odd exponent, and otherwise equals the product of \(1+v_p(n)\)
over split primes. Each positive representation here contributes
two conjugate ideals. In the Gaussian case choose the odd real
coordinate. In the Eisenstein case reduction modulo two is the field
of four elements, and the units select a generator congruent to one
up to sign. That generator belongs to \(\mathbf Z[\sqrt{-3}]\),
and \(n=1\bmod8\) forces its real coordinate odd. The only unpaired
ideal occurs at a square, giving
\[
                 \#\text{representations}=(P_t-[n=\square])/2 .
\]

For nonsquare \(n\), the Gaussian count has parity \(\tau(n)/2\)
since \(n=1\bmod4\). If \(3\nmid x\), then \(n=1\bmod3\)
and the Eisenstein count has the same parity. In both cases any
odd inert valuation forces at least two, and otherwise the omitted
divisor factors are odd. If \(3\mid x\), then \(n=2\bmod3\)
and the Eisenstein count vanishes.

At \(n=y_m^2\) the parity difference is the sum of \(v_p(y_m)\)
over primes splitting in exactly one ring, hence
\([(3/|y_m|)=-1]\) by the two quadratic characters. The axis starts
at \((1,-5,0)\) and follows the one-step map below. Modulo three
its first two coordinates follow \((x,y)\mapsto(y,-x)\), giving
\(y_m=1,2,2,1\bmod3\) cyclically from \(m=1\). Also \(y_m=3\bmod4\).
Thus the extra bit is exactly the one in (2).

## The three-step tree for the Eisenstein count

Use the orientation \(x=1\bmod4,\ y=3x\bmod8\), keeping \(z\)
up to sign. The common one-step map is
\[
       P(x,y,z)=(-(3x+y)/2,(7x-3y)/2,2z).
\]
For \(t=3\) the other map advances by **three** levels. Put
\(h=y+3\sigma z\) and use
\[
     Q_{\epsilon,\sigma}(x,y,z)=
       (h-6\epsilon x,\ 3h+14\epsilon x,\ 4(y-\sigma z)).
\]
Use both \(\epsilon=\pm1\) and both \(\sigma=\pm1\), counting
just one sign of \(\sigma\) when \(z=0\). The maps multiply the
norm \(7x^2+y^2+3z^2\) by four and 64 respectively, preserving
the orientation. Start with the axis seed at level one and include
\((-7,11,4),(5,-17,4)\) at level three. Direct enumeration through
level three gives these seeds and the iterates of the axis.

To invert a child \((X,Y,Z)\) at level \(m\ge4\), put
\(Y=3X+8j,\ Z=4w\). Then
\[
                 X^2+3Xj+4j^2+3w^2=2^{2m-1}.
\]
If \(w\) is even, \(j\) is odd. The inverse of \(P\) is
\((j,-2X-3j,Z/2)\). Its first two coordinates satisfy
\(y^2=9x^2\bmod16\). Since \(y+3x=-2X\) is twice an odd number,
\(y=3x\bmod8\) and \(x=1\bmod4\).

If \(w\) is odd, reduction modulo four gives \(4\mid j\).
Write \(a'=j/4,\ h=X+6a'\). Then
\[
                 h^2+3w^2+28(a')^2=2^{2m-1},
\]
so \(a'\) is odd. Choose the unique sign of \(w\) giving
\(w=h\bmod4\). Recover
\[
        y=(h+3w)/4,\qquad \sigma z=(h-w)/4,\qquad \epsilon x=a'.
\]
This gives a parent of norm \(2^{2m-3}\). Modulo eight \(y\)
must be odd and \(4\mid z\). Also \(y=h=3\bmod4\). Choose the
sign of \(x\) making \(x=1\bmod4\). Reduction modulo sixteen then
gives \(y=3x\bmod8\). These choices give the unique parent and
the stated sign rule. Every jump off the axis has nonzero height,
and all subsequent heights stay nonzero since \(y\) is odd.

## Convergence without color permutations

Write \(l=2\) for \(t=1\) and \(l=3\) for \(t=3\). For \(t=1\)
use the [two-step tree](grid_seven_rotation.md#a-tree-with-jumps-of-one-and-two).
Put
\[
 u=(y+\delta x)/2,\quad s=z/(4u),\quad b=2^{e-5}/u^2,\quad
 A=1+4t s^2-8b,\quad B=2-A .
\]
Then \(\delta x=uA,\ y=uB\). A one-step move multiplies \(u\) by
\(\gamma\) and sends \((s,b)\) to \(p=(2s/\gamma,4b/\gamma^2)\).
A jump multiplies \(u\) by \(\gamma L\) and sends \((s,b)\) to
\[
 q=\left(\frac{V}{\gamma L},\frac{2^{2l}b}{(\gamma L)^2}\right),
 \qquad
 \begin{array}{c|cc}
 t& L&V\\ \hline
 1&A+4\sigma s&B\\
 3&2\epsilon A-B-12\sigma s&B-4\sigma s .
 \end{array}
\]
The height can be signed because both signs of the next jump are
summed. Every \(L=1\bmod4\).

For a starting point off the axis, remove \(\chi(-u)\) and normalize
by \(a^{-j}\) for \(j\) further levels. The resulting scalar series
\(F_j\) satisfy
\[
 F_0=\chi(A),\qquad F_j=F_{j-1}(p)+[j\ge l]\,QF_{j-l},\qquad
 Qf=a^{1-l}\sum_{\text{signs}}\chi(L) f(q).
\]
Use the formal full sign sum even at \(s=0\). Let \(\mathcal L_i\)
mean value order at least \(i\), with variation order at least
\(i+2\nu\) when arguments agree modulo \(2^\nu\).
The [paired cancellation](grid_seven_rotation.md#cancellation-off-the-axis)
applies for each fixed \(\epsilon\) as well. Indeed the two \(L\)'s
differ by \(8s\) times an odd number, their ratio varies by multiples
of \(2^{\nu+3}\), and the two \(q\)'s agree modulo eight. Each \(q\)
gains two digits. Hence \(Q\mathcal L_i\subseteq\mathcal L_{i+2}\).
Substitution by \(p\) gains two orders on functions vanishing at
the origin. These assertions use
\(v(\chi(c)+\chi(c'))=2^{v_2(c-c')-2}\).

All \(F_j\) lie in \(\mathcal L_0\) and equal one at the origin.
Thus \(F_{j+1}+F_j\in\mathcal L_0\) vanishes there. From \(j\ge l\)
these differences satisfy the homogeneous recurrence above. Each
step in the recurrence gains two orders and moves back at most
\(l\) positions. Therefore
\[
               F_{j+1}+F_j\in\mathcal L_{2\lfloor j/l\rfloor}.
\]
In particular \(F_j\) converges uniformly to a single limit \(f_t\).

## Axis input and the exceptional column

Let \(\widehat R_m=a^{-m}R_{t,m}\) for either fixed \(t\). Each
free seed off the axis at level \(k\) contributes
\(a^{-k}\chi(-u)F_{m-k}(s,b)\), which converges. Each point of
the axis at level \(j\ge1\) has
\[
             u_j=\gamma^{j-1}(-5+\delta)/2=-\gamma^j\alpha .
\]
Its jump children at level \(j+l\) contribute
\(\mu_j(F_{m-j-l})\), with
\[
 \mu_j(g)= C a^{1-l}
       \sum_{\text{axis signs}}\chi(L(0,b_j))\,g(q(0,b_j)).
\]
Here take one sign of \(\sigma\) and all choices of \(\epsilon\)
when present. Since \(v_2(b_j)=2j-2\), these functionals converge
on \(\mathcal L_0\) to \(\mu_\infty\) given by \(b_j=0\).
They preserve any uniform lower bound on value orders.

In \(\widehat R_{m+1}+\widehat R_m\) the free seed differences tend
to zero. The rest is
\[
 \mu_{m+1-l}(F_0)+
   \sum_{i=0}^{m-l-1}\mu_{m-l-i}(F_{i+1}+F_i).
\]
The displayed bound on \(F_{i+1}+F_i\) makes the tail uniformly
negligible at any fixed precision. Taking the limit of the initial
terms and telescoping gives \(\mu_\infty(f_t)\), independent of
the phase of \(m\). Adding two consecutive differences therefore gives
\(\widehat R_{m+2}+\widehat R_m\to0\).

By the [four-step theorem](grid_seven_rotation.md#reading-the-columns)
the series \(a^{-m}T_m\) converge by phases modulo four to \(S_i\).
Their error from \(S_i\) has order **exactly \(m\)** for \(m\ge3\),
since successive four-step differences have strictly increasing
orders. On the axis
\[
             a^{-m}\chi(-\delta x_m)=C\chi(1-8b_m)\longrightarrow C .
\]
Equation (2) now gives \(S_i+S_{i+2}=C\) in every phase. Comparing
the two finite depths with their respective limits proves (1).
The same calculation gives the adjacent-phase identity
\[
 S_0+S_1=C\left(
 a^{-1}f_1(1/\gamma,0)+a^{-2}
 \left(f_3(1/\gamma,0)+\chi(-3)f_3(-1/(3\gamma),0)\right)\right),
\]
since the two axis bits in (2) agree in these phases. Only the
restrictions of the two limiting functions to \(b=0\) enter here.
On this line every substitution preserves \(b=0\), and the jump
weights simplify to \(L_\sigma=(1+2\sigma s)^2\) for \(t=1\)
and \(L_{+,\sigma}=(1-6\sigma s)^2,\ L_{-,\sigma}=-3(1+2\sigma s)^2\)
for \(t=3\).

Modulo \(W^d\) the basis \((1+W)^j\), \(0\le j<d\), records the
individual columns. The term \(a^m C\) is the one stated column,
which contains \(x_m\) at this precision when \(m\ge d-1\).
The remaining difference is zero from \(m=d\), and at \(m=d-1\)
it is \(W^{d-1}\), the sum of all column basis elements.

## Does this identify a column for a primality proof?

At \(m\ge d-1\), the exceptional column satisfies
\(-\delta x=\alpha^{2m+1}=5\bmod8\), since \(\alpha=5\bmod8\).
Hence \(2^e-7x^2=9\bmod16\) there. The
[proof progression](grid_seven_search.md#single-label-proof-and-the-size-of-the-missing-query)
requires \(2^e-7x^2=1\bmod16\) already at its first four bits.

There is also an explicit ambiguity in the comparison data. At
precision \(d\) put \(U=1+W\) and
\[
 H=W^{d-2}=\sum_{0\le j<d/2} U^{2j}.
\]
The identity follows by multiplying the polynomial sum by
\(1+U^2=W^2\). Add \(H\) to every normalized row being compared.
Every difference between these rows is preserved, as are all
coarser tables and the coefficients of degrees below \(d-2\).
Multiplication by \(a^m\) permutes the even exponents because
\(\gamma=1\bmod8\). Thus the change flips all physical columns with
\(-\delta x=1\bmod8\), including the desired column, while preserving
the odd logarithmic columns. This construction concerns information
in the comparisons alone. The actual integer seeds supply additional
conditions. [Direct screen on the desired progression](grid_seven_triples.md)

## Checks

The replay enumerates the three-step tree directly through depth
nine. Through depth 17 it checks (2) on 140,120 odd absolute labels
against the Gaussian tree and independent divisor counts. It checks
85,584 column entries at jumps 2, 4, 6, 8 and widths 4 through 128.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_seven_colors.py
~~~
