# A class square and its radix representation

## Protocol · 2026-12-16

Try to get the first signed root at a prime without a
unit search in the [real auxiliary](root_real.md). For
\(D=QN,\ d=(\ell/N)\ell\), fit a prime \(Q=7\bmod8\)
with \((\ell/Q)=(\ell/N)\). Given odd \(B\) with
\(B^2=D\bmod\ell\), use the primitive form
\(F=[d,B,(B^2-D)/(4d)]\) and its restriction
\(f(u,v)=F(u,2v)\). Check the prime-researcher agent's
unimodular completion obstruction for \(f\), including
both signs of the determinant, arbitrary square
determinants and the change to the integral Hessian.
Check a collision at \(N=31,\ Q=7\). Test whether
a singular border can be completed just by finding
a rational isotropic vector cheaply. Record the
cost of obtaining any missing witness.

On the 25 previously labeled TF64 inputs use the
same 17, 19, 23, 29 and 31 and the first suitable
auxiliary. Compute all square roots modulo the small
candidate by independent exhaustive enumeration.
Compare the existence of a unimodular completion to
the CRT condition, literal signed powers and the
proven prime labels. Transport any witnesses from
the short Holzer search. Check a nontrivial singular
border by exact dot products and determinants after
inserting an isotropic vector. Include a prime with
a trivial square-root class and different orientations.

The [sparse argument](quotient_lift.md) applies to
a few arbitrary shifts. Try the much larger support
\(\lfloor jn/m\rfloor,\ 0\le j<m\), with every cell
available, 128-bit signed coefficients on both sides
of a projective root and arbitrary choice of \(m\)
after seeing the input. Use local carry bounds on
the wrapped convolution and a positive real radical
of \(k2^n\). Aim to exclude at least 600,000 cells
at target size, including fresh signed 192-bit
arguments. Test whether a fixed larger coefficient
or an offset window per cell changes the threshold.
Also bound the number of cells for a completion
border carrying two coefficients multiplied by the
short form entries. Check a converse by counting
digit vectors versus the candidate size, and charge
for constructing one when no root is known.

* Test all reliable literal roots on the same TF64
  prime controls at \(1\le m\le5\). Enumerate small
  signed digits or use a meet by modular residues.
  Check every recorded fraction, the carry recurrence,
  its exact real-radical residual by polynomial
  reduction, and the necessary nonzero carry. Include
  artificially supported outputs and fresh primes
  outside the multiplier support. Use an independent
  Cartesian product for a short grid, plus controls
  planted in the permitted square class. Check exact
  target cutoffs at 64, 128, 256, 512, 1024 and 4096
  bits by integer inequalities. Test the accounting
  on ordinary and exceptional cases of the field
  degree, including possible repeated factors.
* Examine one nonzero cyclic carry as an escape.
  Derive a necessary condition at the fresh prime
  using **all** roots of \(X^m-k2^n\) over its residue
  field. Compare with explicit small witnesses and
  search for a counterexample to any proposed
  stronger claim. Use no new ranking holdout, GPU
  time or target-sized arithmetic. Keep the full
  proof and independent verification charges unless
  the new construction fits the price.

### Refinement before measurement

For exactly one carry, take relative norms to
\(\beta=\alpha^{m/a}\), \(a\mid m,\ m/a\) even.
Check the agent's condition that
\((1-\beta)(-\beta)^{-i}\) must be a square over
each finite field factor at \(\ell\), where \(i\)
is the carry index, including when the carry is
divisible by \(\ell\). For negative sign test
positivity at both real embeddings. Use at least the
rational norm and the roots in the prime field for
every divisor through the full \(m\). Count exclusions
for 32 seeded arguments at 20261216 on the 16 raw
multipliers 1 through 46 one modulo three, and test
the original 32-request bank against a single carry
with even \(m\) allowed to vary by probe. Price the
restriction with the first-moment supply model and
the extra bias for odd Dirichlet characters. Give
free selection of carry and digits. Report what the
count implies if requests can be skipped.

For tiny fractions use one witness per square-root
sign when present in the signed ternary alphabet
\(\{-1,0,1\}\), with literal Cartesian checks on the
first three cells. Add the guaranteed larger box
at the least integer \(b\) with \(2bm\ge\operatorname{bits}(N)\)
when \(b\le\lfloor n/m\rfloor\). Generate the latter
by collisions using known roots. Verify every
cyclic carry equation. Seek additional single-carry
examples, including negative signs, with exponents
5, 7, 9, 11, 13 and \(k\le16,\ k=1\bmod3\).

### Stronger sign test before the digit runs

The agent observed that when
\(C^{1/m}-1>4k^2m^2\,2^{2b}\), \(C=k2^n\),
a positive argument with one carry cannot have
a positive lifted residual at either real embedding.
This should force the **same odd index** as for
a negative argument, at every even \(m\). Test the
resulting single necessary character \((NC/\ell)\)
and its parity. If valid use the existing even-character
error, and give a bound on every actual prime in
the pool independent of candidate-supply assumptions.
Check whether carries all supported on odd indices
inherit this constraint without a coefficient limit.
Test all stated size cutoffs with the exact inequality
or a stronger sufficient integer comparison.

### Parity and small carries after the first checks

The first 608 TF64 fractions and 552 additional
fractions had nonzero cyclic carries. Only two of
the former and 24 of the latter had pure even support
at even \(m\), each at a positive sign. Test the
agent's parity observation that only diagonal entries
survive modulo two, forcing every odd-index carry
even on even grids. Check the resulting digit bound
through the first possible one-bit carry regime for
arbitrarily many carries, and the odd-grid parity
restrictions. In the odd-grid single-carry case use
the norm to the rational field. Try eliminating
all \(m\) at once when the only prime three modulo
four allowed in the carry to odd valuation is three.
Use a negative probe one modulo eight with the signs
at three and the product of the primes three modulo
four in the multiplier prescribed. Compare against
the 50% criterion. Check all masks of a tiny odd
prime support and direct arithmetic at signed probes
through 127, and the two opposite-parity carry norm
for small \(m\) by direct polynomial determinants.
Extend the one-carry tests at small size to find
a probe with a genuinely nontrivial relative test
at \(a>1\). Keep the full bank criterion and free
selection of the grid on each request.

### Odd-degree residue check

For any odd grid with one carry, divide the
algebraic norm condition by its absolute norm, as
suggested by the agent. Test whether
\(1+x+\cdots+x^{a-1}\) is forced to be square at
every linear root \(x^a=C\bmod\ell\) for every
\(a\mid m\), including arbitrary carry magnitudes.
Check on the same fractions and the 512 short
target-exponent probes. For the four odd prime
degrees 3, 5, 7 and 11, find the unique root where
the degree is invertible modulo \(\ell-1\). Count
only rejections certified by these individual tests,
granting every other case. Also check all degrees
divisible by any of the four, allowing the degree
to be chosen separately on each probe. Treat the
seeded count as a diagnostic.

## The missing entry in Gauss completion

Let \(N=k2^n-1\) and \(C=N+1\) throughout. Use the
[TF28 mask and probe law](root_real.md). At a prime
\(N\) write \(D=QN\) for the fitted real discriminant,
\(c=(B^2-D)/d\), \(f(u,v)=du^2+2Buv+cv^2\).
Then
\[
 d f(u,v)=(du+Bv)^2-Dv^2.
\]
Since \(B\) is odd, \(4\mid c\). A square value of
the full form \(F\) gives one of \(f\) by
\(f(2u,v)=4F(u,v)\). A primitive square witness
\(f(u,v)=h^2\) gives the root \((du+Bv)/h\).
If \(N\mid h\), then \(N\mid du+Bv\), and \(N\parallel D\)
forces \(N\mid v,u\), impossible. A witnessed proper
equivalence to a composed square supplies a square
value by moving its leading vector back, using a
leading coefficient coprime to \(D\) for composition.

For the symmetric ternary matrix
\[
 T=\begin{pmatrix}d&B&X\\ B&c&Y\\ X&Y&Z\end{pmatrix}
\]
the determinant is \(-DZ-cX^2+2BXY-dY^2\).
Consequently \((BX-dY)^2=-d\det T\bmod D\).
A unimodular completion of determinant minus one
already gives the answer. Conversely a root \(r\)
modulo \(D\) supplies \(X=0,\ Y=r^{-1}\bmod D,\)
\(Z=(1-dY^2)/D\). The part at \(Q\) is short and
guaranteed by the choice of field. The remaining
input is exactly a root modulo \(N\). The other
determinant sign requires \(-d\), impossible at a
prime \(N=3\bmod4\). Using the full Hessian with
diagonal entries \(2d,c/2\) gives
\((BX-2dY)^2=-2d\det T\bmod D\). A determinant of
minus two then gives \(4d\), and minus one gives
\(2d\), which needs an extra normalization.

More generally \(\det T=-s^2\) gives the desired
fraction when \(s\) is a unit. For nonzero \(s\)
divisible by \(N\), suppose a nonzero integral
isotropic vector \(p\) is supplied. Its last
coordinate is nonzero since \(D\) is nonsquare.
Replace the last basis vector by \(p\), giving
new entries \(X',Y'\) and last diagonal zero.
Taking determinants now gives
\(f(Y',-X')=(s p_3)^2\). Divide to a primitive
witness. Even the immediate border \(f\oplus[D]\)
of determinant \(-D^2\) requires the same root
via its isotropic vector. This argument concerns
the specified completion and its explicit witnesses.

At \(D=217,\ N=31,\ Q=7\), the forms
\([107,-89,18]\) and \([-73,85,-24]\) both represent
one at \((1,2)\), hence are principal. The same
principal square-root class works for each. The
roots modulo 31 are respectively \(\{13,18\}\) and
\(\{12,19\}\). The class by itself loses the orientation.

The [border check](root_border.py) used 257 auxiliary
trials and 98,297 small box trials on the fixed TF64
grid. The 95 prime requests passed direct powers.
Of 125 total requests 108 admitted unit roots, and
all 108 gave the isotropic transfer. The direct CRT
check produced 242 determinant-minus-one completions
and verified both matrix conventions on 1,452 pairs.
The exhaustive modular comparison uses the roots
as an oracle. Its literal enumeration has \(N\)
iterations per candidate.

## A lift with hundreds of thousands of digits

Consider the fraction \(A/B\bmod N\) with \(B\) a
unit and \(A^2=dB^2\bmod N\), now using \(B\) for
the denominator. Let \(1\le m\le n\), \(s_j=\lfloor jn/m\rfloor\),
\(T_j=2^{s_j}\), and take \(A=\sum a_j T_j,\ B=\sum b_j T_j\)
for \(0\le j<m\), \(|a_j|,|b_j|\le 2^b\). There is
no limit on how many of the \(m\) positions are used.
A common shift cancels. Offsets in a window from zero
to \(w\) with coefficient one-norm at most \(2^b\)
per cell fit the bound with \(b+w\).

For each ordered pair \(i,j\), write \(i+j=\lambda m+r\).
Then \(\delta=s_r+\lambda n-s_i-s_j\) is zero or one.
Form the integers
\[
 F_r=\sum_{i+j\equiv r\bmod m}
      2^{1-\delta} k^{1-\lambda}(a_i a_j-d b_i b_j).
\]
Thus \(\sum F_r T_r=qN\), by folding \(2k(A^2-d B^2)\).
Each cell has only \(m\) ordered pairs. Set
\[
 H_0=q,\quad H_m=kq,\quad
 F_i+H_i=2^{s_{i+1}-s_i}H_{i+1}.
\]
Successive divisibility by the powers of two proves
integrality of all the carries. Taking their maximum,
including the final one, gives
\[
 (2^{\lfloor n/m\rfloor}-1)\max |H_i|
 \le \max |F_i|\le M=2k m(1+|d|)2^{2b}.
\]
The last carry has magnitude at least that of the first,
so a maximizing outgoing carry always exists.

Take \(\alpha=C^{1/m}>0,\ u_i=T_i\alpha^{-i}\)
and use stars for evaluation on the \(u_i\) basis.
The [radical argument](quotient_lift.md) gives degree
\(m\), a specialization \(\alpha\mapsto1\bmod N\)
and \(\sqrt d\notin K=\mathbb Q(\alpha)\).
In particular \(B^*\ne0\). Folding is exact here,
and summing the recurrence gives
\[
  2k((A^*)^2-d(B^*)^2)=(\alpha-1)J,\qquad
      J=\sum_{i=0}^{m-1}H_i u_i .
\]
Therefore **at least one carry is nonzero**.
This proof needs no prediction model or GRH.
For the Gauss border use
\((BX-dY)^2-ds^2\) with \(|B|\le\ell,\ N\nmid s\)
at prime \(N\). Allow \(X,Y,s\) on the same grid.
The entry \(Z\) can be arbitrary. Replace the factor
\(1+|d|\) in \(M\) by \(4\ell^2+\ell\).

The opposite existence result is elementary. With
unsigned digits below \(2^b\), gaps at least \(b\)
and \(k>1\), all \(2^{bm}\) values are distinct in
\([0,N)\). At a prime, for a mathematical root \(r\),
collide two labels \(A-rB\bmod N\) among the pairs
when \(2^{2bm}>N\). Subtraction gives a signed
fraction with nonzero denominator and digits smaller
than \(2^b\) in magnitude. The literal construction
starts with the wanted root. Building even the list
of distinct strings near the threshold would cost
over \(2^{166096403}\) entries. The count establishes
feasibility of the representation alone.

| Digit bits | Root excluded through \(m\) | Border excluded through \(m\) | Single-carry sign bound through \(m\) | Sufficient \(m\) for existence |
| ---: | ---: | ---: | ---: | ---: |
| 64 | 900,251 | 590,040 | 1,463,404 | 2,595,257 |
| 128 | 668,395 | 481,438 | 938,397 | 1,297,629 |
| 256 | 441,745 | 351,155 | 545,472 | 648,815 |
| 512 | 262,810 | 227,997 | 296,865 | 324,408 |
| 1024 | 145,252 | 133,894 | 155,157 | 162,204 |
| 4096 | 39,410 | 38,524 | 40,115 | 40,551 |

These are uniform sufficient bounds using \(k\le2^{28}\),
\(\ell<2^{192}\). The sign column has the restricted
meaning proved below. All grid sizes may be selected
after seeing the argument.

## What a small set of carries reveals

Call the nonzero incoming positions \(0\le i<m\)
the support. The starred quadratic expression is
a norm from \(K(\sqrt d)\) to \(K\). Taking a field
norm down to any intermediate field preserves this
property with its quadratic extension by \(\sqrt d\),
by transitivity and the two orders of taking norms.
All rational and relative conclusions below remove
nonzero squares inside these norm groups. This
handles divisibility of a carry by \(\ell\).

### Even grids

Put \(\beta=\alpha^2\). If all carries are on odd
indices then \(J=\alpha^{-1}L(\beta)\).
Taking the norm over \(\mathbb Q(\beta)\) gives
\((1-\beta^{-1})L(\beta)^2\) on the right. Its
absolute norm is \(N/C\) times a rational square.
Thus **\(NC\) is a norm from \(\mathbb Q(\sqrt d)\)**.
This reinstates every public test of the
[near-square field](root_real.md), since \(C\) has
square class \(\operatorname{sf}(2k)\). In particular
\((NC/\ell)=1\). With all carries on even indices
the corresponding norm uses \(1-\beta\) and gives
\(-N\) times a square. This is impossible for \(d<0\).

For a single carry and \(d<0\), both real embeddings
at \(\pm\alpha\) make the left side positive, so
\(i\) must be odd and \(H_i>0\). For \(d>0\), the
left divided by \(2k\) is at most \(m^2 2^{2b}\),
since \(|u_j|\le1\). The right divided by \(2k\)
has magnitude at least \((\alpha-1)/(4k^2)\), since
\(|u_i|\ge1/(2k)\). If
\(2^{\lfloor n/m\rfloor}-1>4k^2 m^2 2^{2b}\),
both embeddings must therefore give negative signs.
This again requires odd \(i\), now with \(H_i<0\).
The third numerical column of the table uses this
inequality. A small example outside the size bound
has \(n=5,\ k=7,\ d=17,\ m=4\), digits
\((-1,-1,1,-1),(0,0,-1,0)\) and \(H=(0,0,13,0)\).

For any divisor \(a\) with \(m/a\) even, put
\(\gamma=\alpha^{m/a}\). A single carry requires
\((1-\gamma)(-\gamma)^{-i}\) to be a norm in
\(\mathbb Q(\gamma)\), since all rational prefactors
become squares. At unramified places over \(\ell\)
where this is a unit, it must reduce to a square.
Here \(\ell\nmid m C N\) holds on the target probes.
For \(n=5,k=5,d=13,m=4\), the digits
\((1,1,-1,1),(0,0,-1,1)\) give \(H=(0,0,22,0)\).
Both roots of \(\gamma^2=160\bmod13\) pass.

### Parity and odd grids

Modulo two, off-diagonal pairs cancel. At even \(m\)
there is no diagonal at an odd index, so every such
\(H_i\) is even. If \(\max |H_i|\le1\), **any number
of carries** on an even grid fails for \(d<0\).
The diagonal at \(m/2\) can contribute to slot zero.
The first program check caught the error of imposing
an even seam on every grid. At odd \(m\) the seam
is even. For an odd \(H_i\) the unique diagonal must
have offset one. Thus odd \(i\) needs \(s_i\) even,
and even \(i\) needs \(k,s_i\) odd.

When \(m\) is odd and there is a single carry,
taking the absolute norm gives the necessary rational
norm
\[
        N H_i\,2^{s_i} C^{1-i}.
\]
Indeed \(\operatorname{Nm}(\alpha-1)=N\),
\(\operatorname{Nm}(\alpha)=C\) and \(2k\) has
square class \(C\). For \(d<0,\ |H_i|=1\) its
square class is \(N\) or \(Nk\) by the diagonal
test and \(H_i>0\).

For **any** grid with one carry and any odd
\(a>1\) dividing \(m\), first take the norm to
\(\gamma=\alpha^{m/a}\). Up to a rational constant
the result is \((\gamma-1)\gamma^{-i}\).
Divide this norm-valued expression by its absolute
norm embedded back in \(\mathbb Q(\gamma)\).
The rational constant occurs to the even power
\(1-a\) and \(C^i\gamma^{-i}\) is a square.
Inverting the remainder gives the necessary norm
\[
        \frac{\gamma^a-1}{\gamma-1}.
\]
For every linear root \(x^a=C\bmod\ell\) the
Legendre symbol of \((C-1)(x-1)\) must be one.
When \(\gcd(a,\ell-1)=1\), the unique root costs
a single **short** power with exponent \(a^{-1}\bmod
(\ell-1)\). At \(C=128,\ d=-5,\ a=3\), the rational
norm \(NC=24^2+5\cdot56^2\) passes but \(x=2\bmod5\)
gives \(1+2+4=7\), a nonsquare. Here \(X^3-128\)
is irreducible even though this small \(C\) is a
proper power. A positive witness to the test occurs
at \(n=9,k=7,d=-5,m=3\) with digits
\((9,-14,42),(0,28,0)\), supported at the seam.

### Two opposite parities

For even \(m\) and active odd \(i\), even \(j\),
put \(r=j-i,\ g=\gcd(m,|r|),\ M'=m/g,\ h=r/g\)
and \(\rho=H_j T_j/(H_i T_i)\).
Here \(g,h\) are odd and \(M'\) is even. The extra
factor in \(J\) is \(1+\rho\alpha^{-r}\). Its norm
is \((1-\rho^{M'} C^{-h})^g\) by taking the \(M'\)
distinct conjugates, each \(g\) times. Hence
\[
         N(C-\lambda^2)\quad\text{must be a rational norm},
 \qquad \lambda=\rho^{M'/2} C^{(1-h)/2}.
\]
For \(|H_i|=2,\ |H_j|=1\), the second factor has
square class \(k^h2^e-1\) where
\(e=nh-M'(s_j-s_i-1)\) is odd and \(0<e<2M'\)
by rounding. At \(j>i\) this can restore an auxiliary
that is minus one at every odd prime dividing \(k\).
Then \(N(k^h2^e-1)\) is already a square at those
primes. The single-parity obstruction therefore needs
additional information in the mixed case.

## Effect on the fixed probe bank

For every actual prime in the TF28 mask, \((NC/\ell)\)
is an even nonprincipal quadratic character since
\(N\) and \(C\) are coprime and \(N\) occurs once.
Use the [Dirichlet GRH bound](root_real.md) of
\(\epsilon=10^{-19}\). Over 32 independent weighted
draws the probability that **any** prime in the
actual mask admits all odd-support returns at even
\(m\), or single-carry even grids within the sign
bound, is at most
\(7{,}766{,}338(1/2+\epsilon)^{32}<0.001809\).
Under the original per-position upper prime model
the first moment is below \(2.715\cdot10^{-10}\).
The same ceilings apply to arbitrary numbers of
unit-size carries on even grids by the negative-sign
test, using the odd-character bound below.

For characters of either parity use the same kernel
and shift only to real part \(-1/2\) as in the
[Hecke calculation](cubic_moment.md). For a primitive
odd character the gamma argument is \((s+1)/2\).
There is no trivial zero in the strip, and the
two gamma arguments on the new line have real
parts \(1/4,5/4\), within the same recurrence
and digamma bounds. With \(L=(n+64)\log 2\) the
zero contribution is bounded by
\((4/3)\sqrt X(L/2+5)\) under GRH. The shifted
integral costs below \(100(L+100)/\sqrt X<1\).
Dropping prime powers, nonunits and the short
tail and including the ticket rounding gives
bias below \(1.75\cdot10^{-20}\). The bound
\(\epsilon\) covers the Fourier one-norm of each
affine intersection of signs used here.

Two further bounds allow **either parity of \(m\)**
on each draw with one carry. At \(|H_i|=1\),
require a negative sign, \(\ell=1\bmod4\) and
\((k/\ell)=1\) to obstruct all choices. Indeed
\((N/\ell)=-1\), so neither \(N\) nor \(Nk\)
is a norm and even grids already fail. These
compatible conditions have rank at most three
and the modeled whole-pool upper is
\(7{,}766{,}338\,p_{\rm high}(7/8+\epsilon)^{32}
<0.016253\).

More generally allow the absolute carry to have
any prime support except that among its prime
divisors three modulo four only three itself can
have odd valuation. This includes all magnitudes
through six. Let \(K_3\) be the product of primes
three modulo four occurring to odd valuation in
\(k\). Consider the simultaneous signs
\[
 \sigma=-1,\qquad \ell=1\bmod8,\qquad
 (3/\ell)=(K_3/\ell)=1 .
\]
These conditions have rank at most five and are
consistent by CRT. The candidate character has
its own support. Any possible norm above, for
either parity of \(m\), has square class \(N A\)
with positive \(A\) supported up to squares on
\(2,k,|H_i|\). Take the squarefree representative.
If \(\ell\mid A\), remove its factor by dividing
by \(\ell=\operatorname{Nm}\sqrt{-\ell}\).
The test at \(\ell\) requires \((A/\ell)=-1\)
for the remaining \(A\). At every odd \(p\mid A\)
coprime to \(N\), splitting requires
\((p/\ell)=(-1/p)\) by reciprocity. The product
over primes three modulo four in \(A\) has symbol
one by construction, as it is a product of a
subset of the two prescribed **products** 3 and
\(K_3\), up to squares. All the primes one modulo
four must contribute one, and two contributes one.
This contradicts \((A/\ell)=-1\). Here \(N\nmid H_i\)
is required, automatic for the small range. For
larger magnitudes we require \(H_i\) a unit at \(N\).

The resulting modeled upper for a prime served on
all requests is
\(7{,}766{,}338\,p_{\rm high}(31/32+\epsilon)^{32}
<0.422125\). At 128 digit bits the maximum absolute
carry is at most one through 669,743 cells and at
most six through 672,455 cells. Only the even-grid
unit-size result covers an unlimited number of
nonzero carries in those bands. Add the finite
bank setup risk below \(2^{-65}\) once and charge
the removed small and nonunit draws as in the
[bank analysis](root_real.md). All probability
ceilings concern the original 32 requests. Discarding
incompatible arguments requires a new cost and
retention analysis. They give no compositeness
certificate.

## Measurements and decision

~~~sh
/usr/bin/time -l nice -n 15 python3 -B root_border.py
/usr/bin/time -l nice -n 15 python3 -B root_radix.py
/usr/bin/time -l nice -n 15 python3 -B root_carry.py
~~~

The [radix controls](root_radix.py) checked 770
TF64 root signs after exclusions, with 462 independent
Cartesian comparisons. The signed ternary alphabet
supplied 132 hits. All 476 eligible larger boxes
collided as predicted. The 608 fractions included
158 single carries, 84 on negative requests. Three
prime inputs with \(N+1\) a proper power were skipped,
as were 15 grid and argument pairs with shared factors.
All 552 additional witnesses had nonzero carry, 24
with a single carry. All 60 planted \(d=2k\) cases
had zero carry. The [norm checks](root_carry.py)
tested 2,560 support choices, including 1,024 that
passed the argument test alone, and 495 multiplication
determinants for mixed carries. The first ternary
relative grid gave no split quadratic witness. The
two added algebraic controls exercised three even
relative tests and one odd relative test.

On 32 seeded short arguments, 17,772 proposals
and 2,513 strong tests, the 16 raw target-exponent
rows gave 512 local requests, 220 passing the
\(NC\) sign and 152 passing all near-field signs.
For \(a=3,5,7,11\) the odd tests rejected 117 of 240,
228 of 432, 201 of 416 and 229 of 432 invertible
instances respectively. At least one test failed
on 446 requests. Just seven failed all four. The
same short primes are reused across rows. These
counts describe arithmetic obstructions on raw
inputs with no primality labels or holdout inference.

Final runs on Apple M4, Python 3.14.6 and NumPy used
0.50, 1.33 and 0.31 CPU seconds respectively, 2.39
summed wall seconds and under 53 MiB peak RSS.
Earlier runs and failed controls used about 6.1 CPU
seconds plus small searches. No target powers, GPU
or Colab work. There is no verified reduction in
4,617,173 full paths plus a replay, about 325,150
T4-years for 50% before overhead. A constructive
alternative is to fit the **two** opposite-parity
carries first. Test whether their explicit auxiliary
can produce the missing norm witness at low cost.
It must include finding the two digit vectors, lifting,
checking and failures in the 2.125438-second filtered
price, or meet the original unfiltered price.
