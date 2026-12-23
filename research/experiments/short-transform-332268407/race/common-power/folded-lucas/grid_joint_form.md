# The first doubled-grid probe as a level-nine coefficient

The [first gate](grid_scalar_double.md) \(a_{166096401}(6989131)\)
is one coefficient of a polynomial in the level-nine theta parameter.
Write \(B=2^{332192806},\ Q=2^{22},\ v=1375,\ D=1+3v=4126\).
After extracting the three known Hecke factors \(7,61,88807\), put
\(M=7\cdot61\cdot88807=37920589\). The exact first nonzero term
and the requested term of the resulting form are at

\[
             \frac{DB+277873121}{3M},
       \qquad \frac{5QB+1}{3M},
\]

respectively. The first numerator uses the prime 277,873,121.

Two ways of compressing this calculation run into size bounds.

* Even after the three factors, a space containing the form and
  closed under Hecke operators away from six has dimension above
  \(2^{110730520}\). The independent rows can be witnessed using
  only coefficients before \((D+1)B/(3M)\).
* Before the Hecke factors, discard the leading monomial and keep
  only every eighth coefficient. Matching just the first \(B/8\)
  resulting coefficients by a rational function in the theta
  parameter requires degree at least \(2^{332192801}-3\).

These bounds apply to whole coefficient windows or operator spaces.
Evaluating the isolated requested coefficient without representing
either remains open. [Checks](grid_joint_form.py)

## Folding the gate

Use \(w=W(q)=\sum_{a>0,3\nmid a}q^{a^2}\),
\(X=W(q^3)\), \(P=w^{17}(1+w^3)\), and \(\phi(w)=w+w^2+w^3\).
The [theta identities](proth_eta_field.md) give
\(w^3=\phi(X)\), \(1+w^3=(1+X)^3\) and
\((w+w^4)^3=\Delta(q^3)\), with \(\Delta\) the odd-square series.
Put \(n=(5Q-2)/3-v\), \(wX^v=q^D H_v(q^3)\).
For the first probe the gate correction begins at \(3Q>n\).
The exponents of \(P\) are 17 modulo 24, with coefficients
\(b(t)=\tau(t)/2\bmod2\) on that progression. Consequently

\[
\begin{aligned}
 a_h(n)&=[q^{1+5QB}]P\cdot (wX^v)^B\\
       &=[q^L]F(q),\qquad L=(1+5QB)/3,\\
 F(q)&=w^{vB}\phi(w)^{(B+17)/3}(1+w)^3\\
     &=\Delta(q^3)\, w^{vB}\phi(w)^{(B+8)/3}.
\end{aligned}
\]

The first equality follows by pairing gate position \(n-u\)
with \(t=1+B(3u+1)\). For the second, substitute \(w^3=\phi(X)\)
in the product and divide all exponents by three. Each power of
\(w\) has a weight-one generator and can be padded to a common
weight by a form reducing to one, as in the
[level-nine calculation](grid_run_octets.md).

Let \(F_1\) keep the powers of \(q\) that are 1 modulo three.
This just keeps the corresponding powers of \(w\). Since \(L=1\bmod3\)
it preserves the answer. For \(s\) coprime to six write

\[
            [q^j]T_s f=\sum_{d\mid\gcd(s,j)} [q^{sj/d^2}] f .
\]

The three primes in \(M\) each divide \(L\) exactly once, so with
\(V=T_M F_1\) the desired coefficient is \([q^{L/M}]V\).
For \(3Mj<(D+1)B\), every term with \(d>1\) vanishes by order.
Only the leading monomial of the gate can enter. Thus in this
range, writing \(t=3Mj-DB\),

\[
 [q^j]V =
 \begin{cases}
 b(t)&t>0,\quad t=65\bmod72,\\
 0&\text{otherwise}.
 \end{cases}
\]

Indeed \(DB=1\bmod9\), and \(Mj=1\bmod3\) forces \(t=2\bmod9\).
Combine this with \(17\bmod24\). The least positive solution to
\(t=65\bmod72,\ t=-DB\bmod M\) is 277873121. Primality proves
the leading coefficient. Subsequent allowed inputs in this window
are spaced by \(72M\).

## A large Hecke space inside that window

Set \(p_0=569=65\bmod72\), \(C=p_0 D\), \(H=24CM\) and
\(R=2^{110730906}\). For many distinct \(r\le R\), we construct
a positive input \(t_r=p_0 a^2\) with

\[
      t_r=65\bmod72,\qquad t_r=-DB\bmod Mr,\qquad t_r<2^{87}r^2.
\]

Take \(r=b^2+C c^2\) with \((b,c)=1,\ b=1\bmod H,\ c=0\bmod H\),
both positive. Then \(r=1\bmod H\) and \(b/c\bmod r\) is a square
root of \(-C\). This also has a square root at each prime in \(M\),
as checked directly. Combining them gives \(y^2=-C\bmod Mr\).
Take the least positive simultaneous solution

\[
     a= y\sqrt B\,p_0^{-1}\bmod Mr,\qquad a=1\bmod 18p_0.
\]

It is at most \(18p_0 Mr\), giving the asserted bound. Since
\(p_0\nmid a\), the only odd valuation in \(t_r\) is exactly one,
so \(b(t_r)=1\).

Choose a group of these \(r\)'s with largest-to-smallest ratio at
most \(1+2^{-20}\). For each put \(s_r=(DB+t_r)/(3Mr)\).
It is integral since \(DB+t_r=3\bmod9\). For any two \(r,u\) in
the group,

\[
 3M u s_r=(u/r)(DB+t_r)<(D+1)B
\]

by \(t_r<2^{-20}B\). Thus \([q^{s_r}]T_uV=[q^{u s_r}]V\),
as all \(d>1\) terms again fall below the leading order. On the
diagonal the coefficient is one. For \(u<r\) it is zero since
\(u t_r<2^{87}R^3<B\) implies \(3M u s_r<DB\).
This triangular matrix proves independence. It also gives the same
rank bound for a table of ordinary coefficients indexed by products
\(u s_r\), without any Hecke decomposition.

### Counting the group

Take \(Z=2^{55365442}\) and \(T=\lfloor(Z-1)/H\rfloor>2^{55365390}\).
Use \(b=1+Hi,\ c=Hj\) for \(1\le i,j\le T\), giving \(r<R\).
More than \(T^2/8\) pairs are primitive. A common prime must divide
\(j\) and avoid \(H\), so the number excluded is at most

\[
 \sum_{p\le T}(T/p)(T/p+1)
 \le \tfrac34 T^2+T\log T .
\]

For fixed \(r\), the residue \(b/c\bmod r\) distinguishes the
primitive pairs. Equal residues would give a determinant divisible
by \(r\) of absolute value below \(r\), forcing equal ratios.
There are at most \(2^{\omega(r)}\le\tau(r)\) roots since \(r\)
is coprime to \(2C\). The elementary bound

\[
 \sum_{r\le R}\tau(r)^2\le\sum_{r\le R}\tau_4(r)
                    \le R(1+\log R)^3
\]

uses \((e+1)^2\le\binom{e+3}{3}\) on prime powers, then sums the
choices of the first three factors. Cauchy–Schwarz now counts
at least \(T^4/(64R(1+\log R)^3)\) distinct \(r\)'s. Split each
dyadic interval into \(2^{20}\) equal pieces, fewer than \(2^{47}\)
pieces altogether. As \(1+\log R<2^{27}\), one piece contains more
than \(2^{110730520}\) distinct indices.

## A normalized first block

For \(E_j=\prod_{n>0}(1+q^{jn})\) put \(J=E_3^6/E_1\).
The [eta formulas](grid_run_octets.md) imply \(P=q^{17}J(q^{24})\).
The exact product before the Hecke factors is therefore

\[
          F=q^{(DB+17)/3}\,J(q^8) H_v(q^B).
\]

Remove the leading monomial and divide all remaining exponents by
eight. The first \(B/8\) coefficients are exactly those of \(J\).
Its logarithmic derivative \(S=qJ'/J=qE_1'/E_1\) counts odd divisors
modulo two, detecting an odd square times a power of two. Thus
\(S^2+S=\Delta=w(1+w^3)(1+w)^8\). The equation has no rational
root in \(w\). Adding \(w+w^2\) to a putative root reduces the
right side to \(w^9+w^{12}\), and adding \(w^6+w^3\) further
reduces it to \(w^9+w^3\), with an odd pole order.

Suppose \(A(w)/C_0(w)\) matches \(J\) modulo \(q^{B/8}\), with
both polynomial degrees at most \(d\) and nonzero constant terms.
Set \(T_0=A C_0\) and \(Y=w(1+w^3)T_0'\), now differentiating
in \(w\). Because \(qw'=w(1+w^3)\), the logarithmic derivatives
give \(S T_0=Y\bmod q^{B/8}\). The nonzero polynomial
\(Y^2+Y T_0+\Delta T_0^2\) has degree at most \(4d+12\) and
vanishes to order at least \(B/8\). This proves the degree bound.

## Checks

The [replay](grid_joint_form.py) verifies the actual factors and
leading coefficient, constructs 16 explicit witnesses in one short
interval, and checks the counting constants. The folded modular
polynomial agreed with the direct divisors and the \(H_{1375}\)
gate at five scaled reads, with bits \(1,0,1,1,1\). The normalized
eta block and its derivative were checked through 4,096 terms.
One single-threaded run took 0.325 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_joint_form.py
~~~
