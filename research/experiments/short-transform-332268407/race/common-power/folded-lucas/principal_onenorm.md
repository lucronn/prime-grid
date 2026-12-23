# Recovering all four counts at the original norm

The subsequent [Prime Grid diagonal extension](grid_circle_overlay.md) checked through **17,718,804,481** and removed **6,289** more positions. Use `grid_circle_overlay.remaining_mask()` for the **4,792,240** eligible labels after that pass.

The [16-prime extension](grid_straight_runs.md) checked through **17,873,999,521**. Use `grid_straight_transfer.remaining_mask()` for the **4,790,479** eligible labels after those sixteen layers.

Each positive divisor of \(n=1+MB^2\) corresponds to exactly one signed pair
of points at norm n on a small binary form. This gives all four
[divisor-count residues](principal_orthogonal.md) without visiting
\(n^2,n^3,n^4\). On the previous nine parameter cases, the median CPU time
fell from 55.43 ms to 25.0 µs for the full batch, about 2,218 times
faster. Direct Proth testing took 1.16 µs. The batch contains eight
distinct integers because 257 appears twice.

A separate shared prime scan found **24 new composites** on the
[previous list](principal_words.md), bringing the complete cutoff to
**17,188,351,453**. Of the original 67,108,864 inputs, 62,309,895 are
proven composite, 440 special cases are set aside and **4,798,529
remain eligible**. Each of the 24 new factors gives an exact
representation at the full 100-million-digit scale. The largest
integer in the compressed form and coordinate data takes 43 bits.

[Code, all 24 witnesses and mask reconstruction](principal_onenorm.py)
· [Bound on sharing the computation over different low digits](principal_lowwords.md)

## The two directions of the map

Put \(m=332192807,\ k=2+3t,\ M=2k,\ B=2^{(m-1)/2}\).
The map works generally for integral \(M\ge4,\ B>0\) and n odd.
Use the [primitive reduced forms](proth_eta_lattice.md)
\([a,2t',b]\) with \(ab-t'^2=M\). Identify \((x,y)\) with
\((-x,-y)\), including representations with common factors.
When \(ax^2+2t'xy+by^2=n\), set
\[
 U=(ax+t'y,-y),\qquad V=(t'x+by,x),\qquad
 d=\gcd(n,ax+(t'-MB)y,(t'+MB)x+by).
\]
The columns have determinant n, and the Gram matrix in
\(Q(X,Y)=X^2+MY^2\) divided by n is the given reduced matrix.
The gcd reads the image of the lattice under \(X+MBY\).

Conversely for each \(d\mid n\) use
\[
 \Lambda_d=\{(X,Y):\ X+MBY=0\bmod d,\quad X-MBY=0\bmod n/d\}.
\]
The coordinate change to these two linear forms is invertible at
each prime of n. Thus this lattice has index n. Since
\[
 Q(X,Y)=(X+MBY)(X-MBY)+MnY^2,
\]
the norm divided by n is integral. It is primitive at primes away
from n because the lattice there is unimodular. At \(p^e\parallel n\)
let \(i=v_p(d)\). The two coordinates have exact local ranges
\(p^i\mathbf Z_p\) and \(p^{e-i}\mathbf Z_p\). If \(0<i<e\),
choosing both valuations minimal makes \(Y=0\bmod p\) and the
quotient a unit. At either endpoint take the divisible coordinate
zero and the other a unit. Then Y and the quotient are units.

To verify the converse inclusion for columns from a representation,
let \(i,j\) be their respective minimum valuations in the two
coordinates at p. A vector in their span attains both minima.
Use one of the columns or their sum when the strict minima occur
on different columns. Its norm is divisible by \(p^e\), so
\(i+j\ge e\). The determinant in these coordinates has valuation
e, hence equality holds. The column lattice is exactly the
indicated \(\Lambda_d\), including when d and \(n/d\) share factors.

Choose an oriented reduced basis of \(\Lambda_d\) and write
\((n,0)=xU+yV\). The determinant and the two inner products force
the displayed formulas for U,V. The usual reduced-form boundary
convention gives a unique reduced representative. Its only proper
automorphisms are the two signs since the discriminant \(-4M<-4\).
Thus the correspondence is bijective. The two principal points
\((1,\pm B)\) give the trivial divisors. Any other point certifies
compositeness.

For full counts, sort the resulting divisors and strip every
occurrence of the smallest remaining nonunit divisor of the residual.
That divisor is prime by completeness. Each multiplicity e contributes
\(1+je\) to \(\tau(n^j)\). In particular all four residues can be
computed from the original norm alone.

## Constructing a point without expanding B

Given \(d\mid n,\ d>1\), put
\[
 s=2MB/(1-MB^2)\bmod d^2 .
\]
The denominator is two modulo d, and \(s^2=-M\bmod d^2\).
Reduce the two-column basis \((d^2,0),(-s,1)\) with the norm Q
divided by \(d^2\). Its Gram entries are \(d^2,-s,(s^2+M)/d^2\).
Send each reduced column \((u,v)\) to
\[
             ((u+MBv)/d,\ (v-Bu)/d).
\]
The coordinates are integral since \(u+sv=0\bmod d^2\) and
\(s=MB\bmod d\). The first eigen-coordinate \(X+MBY\) is
\(((1-MB^2)u+2MBv)/d\), divisible by d. The second is \(nu/d\).
The determinant is n, establishing equality with \(\Lambda_d\).
Only \(B\bmod d^2\) is needed to construct the basis. For
columns \((u,v),(w,z)\), the point is
\(x=(z-Bw)/d,\ y=(Bu-v)/d\).

For example, at label 60,967,505 the factor is 17,186,301,257.
The form \([4265,1888,85978]\) has a point
\[
  x=\frac{176692193-3738281764884B}{17186301257},\qquad
  y=\frac{41539514+792805504361B}{17186301257}.
\]
The replay verifies the constant, linear and quadratic coefficients
of the norm identity, integrality and the two lattice conditions with
small integers. Construction and verification of all 24 points took
0.36 CPU ms **after** the trial factors were known.

## Sharing over the multipliers

For each odd prime \(p>3\) solve the affine label condition once,
\(3t=-2-2^{-m}\bmod p\). At each matching label find e by powering
modulo successive powers of p. Multiply the four residues by
\(1+je\) and add \(e\lfloor\log_2 p\rfloor\) to an integer score S.

For a complete calculation take
\(P=2^{\lceil(m+\operatorname{bitlength}(3T-1))/2\rceil}\),
\(0\le t<T\). After primes through P, the residual is one or a single
prime above P. Let \(b_t=m+\operatorname{bitlength}(2+3t)\).
If a large prime remains, \(S< b_t/2\) since the part already
accounted for is smaller than \(\sqrt n\). Otherwise
\(S>(2/3)\log_2 n\ge b_t/2\) for these sizes, since all primes are
at least five. Thus the score tells us exactly when to multiply by
the four final factors \(1+j\). It uses at most 29 bits on the real
list, without constructing the residuals. This is a shared sieve.
The real cap would be \(2^{166096418}\), far beyond the budget.

The complete calculation on 4,096 labels per row included prime
generation and all adjustments. Factorizations independently matched
every residue. The Proth comparisons used base three.

| m | Primes | Shared counts, CPU ms | Proth, CPU ms |
|---:|---:|---:|---:|
| 15 | 635 | 6.00 | 2.48 |
| 19 | 580 | 10.99 | 5.78 |
| 23 | 480 | 29.70 | 6.48 |
| 27 | 487 | 95.67 | 7.31 |
| 31 | 399 | 360.89 | 7.60 |

At the prize exponent the new interval was
\(17186254301<p\le17188351453\). A segmented sieve and an
independent FLINT loop agreed on 89,305 primes and 375 raw hits,
using respectively inverse powers for M and Fermat inversion for k.
The eligibility mask retained 24 hits, each checked by positive
powering modulo \(p^2\). No special label was hit. The revised
low-bit-first mask has SHA-256
`9f3f9918e40cec29a753608a66fbaeba400a0c37fd95edfb9abde61b32165868`.

## Can mixed real and modular constraints skip the search?

Consider covering a reduced form's real ellipse and local solutions
at all primes through \(P=17188351453\). An integer polynomial F
can force a zero at a putative integral point by showing
\[
             |F|_\infty < \prod_{p\le P}p^{v_p(F)} .
\]
The valuation on the right is evaluated at each local point.
Even allowing arbitrary degree, disconnected windows and different
thresholds in each window, a cover of the full product needs more
than \(2^{51000000}\) distinct nonzero polynomial restrictions.
This applies to every form with a local integral point at each
prime in the sieve, in particular the principal form. A separate
argument relating the real and local coordinates could narrow
the product that needs covering.

Write \(X=ax+t'y,\ Y=y,\ A=an\) so \(X^2+MY^2=A\).
Clear denominators and reduce F on this conic to \(G(Y)+XH(Y)\).
Clearing by powers of a preserves the comparison because all prime
factors of a are in the sieve. A nonzero constant cannot succeed.
For \(d=\max(\deg G,1+\deg H)>0,\ u^2=-M,\ w=X+uY\), form
\[
 g(w)=(2u)^d w^d F\left((w+A/w)/2,(w-A/w)/(2u)\right).
\]
Its degree is \(2d\) and leading coefficient \(c=G_d+uH_{d-1}\ne0\).
At each p choose the sign of u minimizing \(v_p(c)\). The integer
norm gives \(\prod_{p\le P}p^{v_p(c)}\le|c|\).

For uniform angle on \(|w|=\sqrt A\), the real random variable
\[
 U=\left(\frac{|F|}{|c|}
      \left(\frac{2\sqrt M\,e^2}{\sqrt A}\right)^d\right)^{1/(2d)}
\]
satisfies \(\Pr(U\le s)\le s\) for \(0<s<1\), where e is Euler's number.
Indeed for a closed sublevel set of relative length \(\delta>0\)
choose a semicircle containing at least half its measure. Its
\(2d+1\) equally spaced quantiles by sublevel measure have chord
separations at least \(2\sqrt A\,\delta |i-j|/(2d)\). Interpolating
g at those points bounds the leading coefficient by
\(\sup |g|\,(e/(\sqrt A\,\delta))^{2d}\) on that set, using
\(k!\ge(k/e)^k\). Rearrangement gives the claim.

At each p start at an integral local solution \(w_0=X_0+uY_0\).
Take h uniformly in the p-adic integers subject to
\(1+Mh^2\) being a unit. Set \(w=w_0(1+uh)/(1-uh)\).
This stays in the original lattice since the new numerator of
\(X-t'Y\) is \((1-Mh^2)(X_0-t'Y_0)-2h(MY_0+t'X_0)\),
divisible by a. For \(\lambda_p=v_p(2u)+v_p(w_0)\),
\[
 v_p(w(h)-w(h'))=\lambda_p+v_p(h-h'),\qquad
 \prod_{p\le P}p^{\lambda_p}\le2\sqrt M\,a .
\]
The last inequality uses \(p\nmid n\) and \(w_0\bar w_0=an\).

For any root \(\alpha\) of g put
\(Z_\alpha=\max(0,v_p(w-\alpha)-\lambda_p)\).
If \(Z_\alpha>t\ge0\), all such h lie in a single residue class
modulo \(p^{1+\lfloor t\rfloor}\) by the ultrametric inequality.
After conditioning, the probability is at most
\(C_p p^{-1-\lfloor t\rfloor}\), with \(C_2=1\) and
\(C_p=(1-2/p)^{-1}\) otherwise. Summing the geometric layers gives
\[
 \mathbf E\,p^{2 Z_\alpha/3}\le
          1+C_p(p^{-1/3}+p^{-2/3}).
\]
Factoring g bounds \(v_p(F)\) above by
\(v_p(c)+d\lambda_p+\sum_{\alpha}Z_\alpha\), counting roots with
multiplicity. The arithmetic-geometric mean inequality gives the
same moment bound for the average of the \(2d\) root variables.

Take the real and local choices independently. Conditional on
the local coordinates, success requires
\(U<2e\sqrt M\,a^{1/4}n^{-1/4}\prod p^{\sum_\alpha Z_\alpha/(2d)}\).
Since \(\Pr(U<s)\le s^{2/3}\) for every positive s, the log base two
of the total success measure is at most
\[
 \frac23(3+29/2+15/4-m/4)
 +\frac{300+1.021(8/30)(3/2)P^{2/3}+9P^{1/3}}{\log 2}.
\]
Here \(M<2^{29},\ a<2^{15}\). For the first prime sum use \(C_p\le3\)
through 100, then \(C_p<1.021\) and at most eight primes per block
of 30. For the second sum use all integers and \(C_p\le3\).
The interval calculation gives a bound below \(-51407324\).
All regions certified by the same polynomial are included in its
success measure. The union bound proves the covering claim.

## Additional checks

The full binary correspondence matched trial division in 3,139
cases with \(4\le M<150,\ 1\le B<30\) and n odd, including 469
cases with repeated prime factors. It gave 15,774 distinct
divisor incidences. The compact construction recovered the assigned
divisor in all 3,195 tests with B a power of two. The direct binary
loop still checks through \(\lfloor\sqrt{an/M}\rfloor\) per form,
at least \(2^{166096403}\) iterations for the principal form alone.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_onenorm.py
~~~
