# How often can a sign beside the midpoint be right?

## Protocol · December 21, 2026

The [moving-shift argument](gfn_cm_moving.md) left very
small lower bounds when the coefficient is ±1 and the
exponent has kernel one or two. Fix the offsets −2, −1,
1 and 2 initially. These are closest to the midpoint
and each has a direct reduction to a rotation on cosets
of roots of unity. Use both original branches, both
coefficients and both choices of accepted sign. The
question is how many inputs at a prime would be lost
by retaining only that sign. Price the consequence for
a hypothetical half-length screen under explicit
continuation and composite assumptions.

* Seek a lower bound above 3% independent of the huge
  multiplicative order used in the earlier iterate.
  Average sign autocorrelations on multiplicative cosets
  and compare forced lags with a second moment on the
  whole field. A prime-researcher suggested powers of
  a coset rotation, in particular lags ±2 and ±6.
  Check distinctness, the two exceptional coefficients,
  the change of sign under inversion and the three
  distinct roots when one of the four roots repeats.
  Test whether disjoint cosets improve the bound.
* Check every prime \(p=M^2+1,\ 32\mid M,\ M\le 2000\)
  under a small direct-memory cap. Compare normalized
  averages against literal powers and direct branch
  counts. Require every inequality in the new proof,
  including the mixed row averages, to hold. Compare
  full moments with a second formulation on small fields.
  Check collisions when divisibility is weakened and
  check that ignoring dependence of a lag on a row
  can give wrong answers. The earlier unit scan used
  M≤256 and the independent scan reached M=400.
* Apply any proved obstruction only to the indicated
  seed law. The actual witness three has both neighbor
  signs positive at the physical grids, so it needs a
  [separate test](gfn_cm_base_three.md). A sign rule
  losing primes may be used for ranking only with recall
  and composite costs accounted for. Give no speed
  credit from prime-only checks or an unproved composite
  model. Use single-threaded local arithmetic only.

### Additional protocol before the lag census

Try the following sharpenings from the independent
derivation. For even offsets use both the squares of
nonsquares Y and their squares W in the same complete
moment. For odd offsets use Y and the nonsquares X.
Require a loss above \(1/30\) in both cases and above
4.279% for odd offsets if the sharper bound holds.
Check the latter from \(M=160\) with \(32\mid M\).
For the even bound retain its finite error and use
\(M\ge1024\) for the uniform numerical statement.
Require identical empirical minima at the independently
computed M=160,224,256,384 and the same full-field
moments rounded to six decimals. Use M=160 for the
literal second implementation of the moment expansion.

Also compare four offsets \(\pm k,\pm2k\) at once
for odd k prime to M. Composing two power permutations
can cancel k in the exponent modulo \(M^2/2\).
Prove a lower bound for the sum of two error rates,
even allowing a different branch and a different choice
of coefficient ±1 on every test. Check each combination
by its minimum over those choices for odd k through 15
coprime to M, on every earlier field through 400.
Keep the individual and pairwise conclusions distinct.

## The loss bounds

At a prime \(p=M^2+1\) with \(32\mid M,\ M\ge1024\),
choose either [initial branch](gfn_cm_moving.md) uniformly,
a coefficient \(a=\pm1\) and a sign to retain for
\(\chi(x^{M+k}-a)\). Let \(\beta\) be the fraction
discarded. For \(k=\pm1\) we get **more than 4.279%**
and for \(k=\pm2\) **more than 1/30**. The proof
applies to every prime of this shape, including the
shift-one, shift-four and shift-seven grids.

Write \(f(u)=\chi(1-u)\), X for the nonsquares,
\(Y=X^2,\ W=Y^2,\ n=|X|=M^2/2\). The sizes of Y
and W are \(n/2,n/4\). Write A for the chosen branch,
of size \(n/4\), with \(f(x)=\eta,\ f(-x)=-\eta\)
on A. The set \(D=A\cup(-A)\) is exactly the part
of X with \(f(x^2)=-1\). Each negative y in Y has
one square root in A. The function f is balanced on Y.
The [earlier counts](gfn_cm_moving.md) prove these facts.
Negation interchanges the branches and \(x\mapsto-1/x\)
preserves each one. In all these tests the indicated
powers cannot equal ±1 by their two-parts.

### A complete second moment

For \(d=1,2\), take \(L=dM,\ K=\mu_L\) and
\(P_d=\mu_{M/(2d)}\setminus\mu_{M/(4d)}\), a set
of \(M/(4d)\) rotations. For \(a\in P_d\) put
\[
 C_a(y)=\frac1L\sum_{v\in K} f(vy)f(avy),\qquad
 Q_d=\frac1{|Y|}\sum_{a\in P_d}\sum_{y\in\mathbb F_p} C_a(y)^2 .
\]
These are full-field sums, including zero. On each K
coset the correlation is constant and
\(C_{1/a}=C_a\) since \(a\in K\).
We have \(Q_1<3,\ Q_2<5/4\).

Indeed, expand the square before dividing by \(L^2\).
The diagonal contributes at most Lp. For the other
terms scale the field variable so the four factors
have coefficients \(1,a,b,ab\) with
\(b\in K\setminus\{1\}\). If \(b=a\) or \(1/a\)
the repeated root leaves a quadratic with two simple
roots and one removed value. Its absolute sum is at
most two. Otherwise the four roots are distinct and
the leading coefficient is a square. The smooth
projective double cover has genus one and two points
at infinity. Hasse bounds the character sum above by
\(\lfloor2\sqrt p\rfloor-1=2M-1\). Therefore
\[
 Q_d\le \frac{M/(4d)}{|Y|}
 \left(\frac pL+(1-1/L)(2M-1)\right).
\]
Substitution gives the two strict bounds.

### A rotation on Y cannot track the signs too closely

Let \(T(y)=\theta y^{1+Mu}\), with u any odd
integer and \(\theta=\pm1\). This permutes Y. Write
\(h(y)=\theta y^{Mu}\). It has order with two-part
\(2^{v_2(M)-1}\), and it is unchanged on multiplying
y by any M-th root. Thus \(T^j(y)=yh(y)^j\).
Suppose \(f(Ty)=\sigma f(y)\) except on a fraction
\(\delta\) in Y, for either \(\sigma=\pm1\).
For positive even j the mean of \(f(y)f(T^j y)\)
is at least \(1-2j\delta\), by a union bound along
the orbit. For \(j=2,6\) the lag \(h(y)^j\) lies
in \(P_2\) and is constant on the \(\mu_{2M}\)
coset of y. Consequently the same lower bound holds
for the mean of \(C_{h(y)^j}(y)\) on Y. The two
lags and their inverses are distinct since the order
of h is divisible by 16.

A second contribution uses **the same** \(Q_2\).
The identity \(f(y)f(-y)=f(y^2)\) gives
\(f(Rw)=f(w)\) except on at most \(2\delta\) of W,
where \(Rw=w^{1+Mu}\). This map permutes W. The lag
\(b(w)=w^{Mu}\) belongs to \(P_2\). On multiplying w
by \(v\in\mu_{2M}\), b changes by \(v^{Mu}=\pm1\)
equally often. Changing variables inside the average
therefore gives
\[
 \mathbb E_W C_{b(w)}(w)=\mathbb E_W C_{-b(w)}(w)
 =\tfrac12\mathbb E_W f(w)\big(f(Rw)+f(-Rw)\big)
 \ge \tfrac12-4\delta-\sqrt p/|W|.
\]
For the inequality replace \(f(w)\) by \(f(Rw)\)
at cost at most \(4\delta\), then apply the
[coset sum bound](gfn_cm_moving.md) to \(W^2\).
The four lags \(\pm b,\pm1/b\) are distinct since
the order of b is divisible by eight.

Keep just these terms over disjoint Y and W in the
complete moment. Jensen's inequality and
\(|W|/|Y|=1/2\) yield, with \(x_+=\max(0,x)\),
\[
 5/4> Q_2\ge 2\left((1-4\delta)_+^2+
    (1-12\delta)_+^2+
    (1/2-4\delta-\sqrt p/|W|)_+^2\right).
\]
At \(\delta=1/15\) the right side exceeds \(5/4\)
even with \(\sqrt p/|W|\) replaced by \(8(M+1)/M^2\)
at M=1024. Thus **\(\delta>1/15\)**.

For an even offset \(k=\pm2\), let
\(Sy=\theta y^{1\pm M/2}\), taking the sign of k
on the exponent of M. Inversion leaves f unchanged
on Y, so this accounts for both exponents and both
coefficients. A selection with loss \(\beta\) on A
gives \(f(Sy)=\sigma f(y)\) with the **same error
fraction** \(\beta\) on Y. This follows by balance
on Y and the bijection between A and its negative
sign half. The square map of this permutation is
\(S^2y=-y^{1\pm M}\) since \(y^{M^2/4}=-1\).
It makes at most \(2\beta\) errors. Hence
\(\beta>1/30\).

### Sharper bound for an odd offset

For \(k=\pm1\), reduce to
\(T(x)=x^{1\pm M}\) on X. Negating x handles
coefficient −1 by choosing the other branch.
Inverting a nonsquare reverses f, which can be
absorbed in the selected sign. Let \(b=\beta n/4\).
For some sign \(\sigma\), \(f(Tx)=\sigma f(x)\)
holds on A except at b inputs. The same is true on
\(-A\) by applying \(x\mapsto-1/x\) on A and
inverting. Thus at most \(2b\) errors occur on D.
Leaving D requires an error at x or −x, so at most
\(4b\) inputs in D leave it on a step.

On the negative half of Y, multiply the two equations
at x and −x to obtain \(f(Ty)=f(y)\) except on at
most \(2b\) inputs. By balance there are at most \(4b\)
errors on all Y, a fraction \(2\beta\). This alone
gives the preceding bound. For the stronger claim use
\(Q_1\). On Y the powers \(j=1,3,5\) and their
inverses give six distinct lags in \(P_1\), constant
along K. The corresponding mean correlations are at
least \(1-4j\beta\).

On X take \(j=2,6\). On D the relation
\(f(T^jx)=f(x)\) can fail at at most
\((j-1)4b+2b\) inputs. Indeed at the first \(j-1\)
steps guard both signs at x and −x to stay in D,
and at the last step guard just the sign at x.
Write \(a_j(x)=x^{\pm Mj}\). The difference of the
two correlations averaged over X is
\[
 \mathbb E_X(C_{a_j(x)}(x)-C_{-a_j(x)}(x))
 =\mathbb E_X (f(x)-f(-x))f(T^jx)
 \ge 1-(4j-2)\beta .
\]
The eight lags from both signs and inverses for these
two j are distinct even at \(v_2(M)=5\). For two
correlations A,B, their squared sum including inverses
is \(2(A^2+B^2)\ge(A-B)^2\). Using \(|X|=2|Y|\)
and Jensen again gives
\[
 3> Q_1\ge 2\sum_{j\in\{4,12,20,6,22\}}(1-j\beta)_+^2 .
\]
The lower expression exceeds 3 at \(\beta=.04279\).
This proves the stated strict loss for either odd
offset without a long iterate.

### Four offsets at an arbitrary unit

Let k be any positive odd integer coprime to M and
use the four offsets \(+k,-k,+2k,-2k\). Write the
induced permutations of Y as
\(T_c(y)=\theta_c y^{q_c},\ q_c=k+cM/2\), with
\(c=2,-2,1,-1\) respectively. A negative offset
uses inversion. For an odd offset use negation to
absorb the coefficient on X, so \(\theta_c=1\).
For an even offset either sign is possible. The
preceding reductions before any rotation show that
agreement up to some sign on Y fails on at most
\(2\beta_c\) for odd offsets and \(\beta_c\) for
even offsets.

The composition \(T_c T_d^{-1}\) has error bounded
by the sum of these two errors, with exponent
\[
                    1+(c-d)(M/2)q_d^{-1}\pmod n
\]
and a possible sign on its input value. The odd
inverse exists modulo n. For two even offsets this
is the rotation already bounded, with odd u. For
mixed offsets its square has exponent
\(1+Mu+n/2\) for odd u, giving the same type of
rotation after doubling the error. For two odd
offsets the exponent is \(1+2Mu\). In this case
only Y is needed in \(Q_2\), with lags ±1 and ±3
of that rotation. The output relation for each odd
offset on Y has positive sign by the two-sign product.
Thus if \(\delta\) bounds the error of this last
composition then
\(5/4>2((1-2\delta)_+^2+(1-6\delta)_+^2)\)
forces \(\delta>1/8\).

Consequently, allowing separate choices on every test,
\[
 \beta_{\rm odd}+\beta'_{\rm odd}>1/16,\qquad
 \beta_{\rm even}+\beta'_{\rm even}>1/15,\qquad
 2\beta_{\rm odd}+\beta_{\rm even}>1/30 .
\]
**At most one of the four tests can lose at most
1/90** of the inputs on its chosen prime branch.
This leaves a single unusually good offset in a group
possible. No assumption of independent errors was made.

## Measurement and scope

The [replay](gfn_cm_lags.py) stores \(f(g^i)\) in
exponent order for a primitive g. A coset becomes
one cyclic sign word. Its disagreement with a rotation
gives the correlation, with the zero at one corrected
individually. Include y=0 separately. For M=160 the
quartic expansion gave every same second moment. At
that field the mean of \(f(y)f(y^{1+M})\) over Y is
1/50. Replacing the moving lag by the first fixed one
gives −3/200. At M=16 the four powers ±2 and ±6
collide on an order-eight cycle.

All 16 eligible primes through M=2000 passed. The
first four fields agreed with the independent literal
powers and cyclic masks on both rates and both moments.
There were 6,404,160 lag and row pairs, 256 nearest
branch tests, and another 416 tests covering 26
four-offset comparisons at the four smaller fields.
The latter are finite checks also below the uniform
size threshold. The lowest observed minority was
48.5596% for odd offsets and 49.3815% for even ones.
Across the twelve fields above 400 the minima were
49.7535% and 49.6335% respectively. These finite
rates do not extrapolate to the target size.

If a screen costs half a primary test and a fraction
u of composites continue at exactly half cost, the
ideal rare-prime speed ratio is
\((1-\beta)/((1+u)/2)\). At \(u=1/2\) even the
lowest measured minority gives below .686×. The
analytic floors alone leave a saving possible if
the large-scale rates differ greatly. The actual
witness three needs a separate test. No gain is
credited and no valid prime is discarded.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cm_lags.py
~~~

One M4 thread used 4.07 CPU / 4.26 wall seconds,
peak RSS 99,500,032 bytes. The field and threshold
pilot took .14 CPU seconds. The two small row checks
used .35 CPU seconds including a price calculation.
Independent powers and moments used .45 CPU seconds
including field selection. No GPU or cloud work.
