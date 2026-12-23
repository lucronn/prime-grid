# How far the sparse reciprocal carries into a 32-bit word

For every [sparse label](proth_binary_sparse.md) an explicit cutoff
guarantees the exact word. **At least one cutoff three to five terms
earlier gives the correct word with probability below
\(1.58\cdot10^{-9}\)** over the [original draw](proth_floor_window.md).
This result uses a quadratic invariant and a Fourier estimate. A
separate logarithm bound explains why truncating at the nominal
shift leaves a huge absolute remainder. [Exact replay](proth_binary_tail.py)

## A sufficient cutoff

Use the sparse parameters \(m=166216052,\ T=2^{m-1},\ U=uT\),
\(A=u^2+4s^2<2^{42}\), \(n=((U+u)^2+4s^2)/A\), and the shared
exponent \(E\). Write
\[
 Q_0=0,\quad Q_1=1,\quad Q_{j+2}=2uQ_{j+1}-AQ_j,\qquad
 S_J=A\sum_{j=1}^J\frac{(-1)^{j+1}Q_j}{U^{j+1}} .
\]
Multiplication by \(n\) and cancellation using the recurrence give
\[
 R_J=\frac1n-S_J=\frac{(-1)^J B_J}{nU^J},\qquad
 B_J=Q_{J+1}+\frac A U Q_J.
\]
For \(z=u+2is\), let \(\alpha=z/\bar z\) and
\(\beta=(U+z)/(U+\bar z)\). Expanding \(Q_j=(z^j-\bar z^j)/(4is)\)
gives
\[
 |B_J|=\frac{A^{(J+1)/2}|U+z|}{4sU}
          |\alpha^{J+1}-\beta| .
\]
In particular, with \(\rho=\log_2(U/\sqrt A)>m-22\),
\[
 |R_J|<\frac{\sqrt A}{sn}2^{-\rho J}.
\]

Let \(L=2^{32}\), let \(q\) be a prime between \(2^{63}\) and
\(2^{64}\), and \(1\le t<q\). The desired word and the truncation are
\[
 X=\left\lfloor\frac{Lt2^E}{qn}\right\rfloor\bmod L,\qquad
 X_J=\left\lfloor\frac{Lt2^E S_J}{q}\right\rfloor\bmod L .
\]
The exact argument lies at least \(1/(qn)\) from any integer
because \(q\nmid Lt2^E\). The perturbation is strictly smaller than
that distance whenever
\[
 J\ge J_*=\left\lceil\frac{E+117}{\rho}\right\rceil ,
\]
using \(Lt\sqrt A/s<2^{117}\). Thus \(X_J=X\) for all such \(J\).
This certificate assumes exact evaluation of \(S_J\), including
the odd denominator from \(u^{J+1}\).

## Word failure a few terms earlier

Put \(c=A/U\). The recurrence gives the invariant
\[
 B_{J+1}^2-2u B_{J+1}B_J+A B_J^2=A^J(A+2uc+c^2).
\]
Bounding the left side by \((|B_{J+1}|+\sqrt A |B_J|)^2\)
shows that one of \(K=J,J+1\) satisfies
\(|B_K|>A^{K/2}/2\). Fix such a \(K\) for
\[
 J=\left\lfloor\frac{E-2m-66}{\rho}\right\rfloor-1 .
\]
Here \(2<(2m+183)/\rho<3\), so \(3\le J_*-K\le5\).
For \(w=2^E R_K\), the invariant and \(n<2^{2m}\) give the lower
bound below. The upper bound follows from the preceding estimate on
\(|R_K|\) and \(2m+66\le E-\rho K<2m+66+2\rho\).
\[
 2^{65}<|w|<2^{4m+90}.
\]

Choose \(q\) uniformly among the indicated primes. Given \(q\),
let \(t\) be the absolute difference of two uniform residues,
redrawing the pair at fixed \(q\) if equal. A word match implies
\(\|tw/q\|<1/L\), with \(\|\cdot\|\) distance to the nearest integer.
Take \(D=L/2\). The kernel
\[
 \left|D^{-1}\sum_{a=0}^{D-1}e^{2\pi iax}\right|^2
\]
is at least \(4/\pi^2\) on that interval. Its constant term is \(1/D\)
and all Fourier weights are nonnegative with sum one.

For \(1\le b<D\) let \(j\) be the nearest multiple of \(q\) to \(bw\).
Then \(0<|j|<2^{4m+125}\). Before conditioning on a nonzero
difference, the cosine mean is
\[
 \left|\frac1q\sum_{a=0}^{q-1}e^{2\pi iabw/q}\right|^2
 \le C\,\operatorname{sinc}^2(bw-j),\qquad
 C=(22/7)^2/4 ,
\]
by the sine quotient, with \(\operatorname{sinc}(y)=\sin(\pi y)/(\pi y)\)
and the continuous value at zero. A fixed \(j\) permits at most
\(H=\lfloor(4m+125)/63\rfloor=10553402\) choices of \(q\), since \(q\mid j\).
Parseval gives \(\sum_{j\in\mathbb Z}\operatorname{sinc}^2(bw-j)=1\).
Using the [population bound](proth_floor_window.md#bounding-composite-matches)
\(P=1.5\cdot10^{17}\) and conditioning on distinct residues,
\[
 \Pr[X_K=X]\le C\left(\frac1D+\frac{CH}{P}\right)
                 \frac{2^{63}}{2^{63}-1}<1.58\cdot10^{-9}.
\]
This holds for the selected \(K\) fixed before drawing \(q,t\).
It makes no assertion about every earlier cutoff or a method that
computes the remainder modulo one.

## Absolute error at the nominal shift

The following stronger range for absolute error uses a separate
theorem. For \(0\le J\le E\), \(\alpha^{J+1}\ne\beta\):
for any prime \(p\mid A\) the numerator
\(UQ_{J+1}+AQ_J\equiv U(2u)^J\bmod p\) is nonzero.
Take principal logarithms and choose \(k\) so that
\[
 \Lambda=(J+1)\log\alpha-\log\beta-2k\log(-1)
 \quad\text{has}\quad |\operatorname{Im}\Lambda|\le\pi .
\]
This is a nonzero purely imaginary linear form.

Use Baker and Wüstholz, *Logarithmic forms and group varieties*,
J. Reine Angew. Math. **442** (1993), 19–62. For \(l\) logarithms
over degree \(d\), put
\(h'(a)=\max(h(a),|\log a|/d,1/d)\) with absolute logarithmic
height \(h\). The bound is
\[
 \ln|\Lambda|>
 -18(l+1)!\,l^{l+1}(32d)^{l+2}\ln(2ld)
 \left(\prod_i h'(a_i)\right)\ln B
\]
for \(B\ge e\) bounding the absolute integer coefficients. A vanishing
coefficient can be dropped. Here \(l=3,\ d=2\), giving a constant
below \(2^{47}\). The heights \(h'(\alpha),h'(\beta),h'(-1)\)
are below \(2^6,2^{29},2^2\) respectively. For a Gaussian ratio
\(v/\bar v\), its height is at most \(\ln |v|\) by clearing the
denominator in its quadratic polynomial. From
\(R=\operatorname{lcm}\{u<2^{21}:u\text{ odd}\}<2^{2^{22}}\)
and \(E=2^{m-2}R^2(1+2^{m-2})\), we have \(E<2^{341000000}\).
Thus \(B=E+4\) suffices and \(\ln B<2^{29}\). Consequently
\[
 |\alpha^{J+1}-\beta|=|e^\Lambda-1|
 \ge 2|\Lambda|/\pi>2^{-2^{120}},\qquad
 |2^E R_J|>\frac{2^{E-\rho J-2^{120}}}{2n}.
\]

Write \(d_0=\lfloor E/(m-1)\rfloor\). Since \(u<2^{21}\) and \(s\ge1\),
\(m-1-\rho=\tfrac12\log_2(1+4s^2/u^2)>2^{-41}\).
Also \(d_0\ge2^{332432072}\). Even at
\(J=d_0+2^{332432000}\) one has
\(E-\rho J>2^{332432030}\). Hence a bounded number of extra terms
around \(d_0\) leaves a huge absolute tail. Wrapping modulo one
is precisely why the preceding word estimate is separate.

## Scaled checks

The replay builds the prefix numerator directly and verifies the
remainder identity by integer arithmetic. With \(r=3,\ E=37440\),
the two labels are \(n=3329,11521\), both with \(d_0=5348\).
Across all \(1\le t<q\) for odd primes \(q\le31\), zero of 296
words matched at \(d_0\) and zero at \(d_0+64\). The smaller
\(t\)-specific uniform bounds using \(t\le30\) gave 296 of 296 matches.

For the recorded 64-bit \(q\) and eight multiples of the recorded
\(t\) modulo \(q\), neither adjacent cutoff matched on either label
in 32 checks. All 16 words matched at \(J_*=6433,5577\) respectively.
These checks use exact integer quotients. The cost of evaluating
a prize-size prefix or its carry remains unresolved.
