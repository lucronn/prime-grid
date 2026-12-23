# Complete rational power symbols on the generalized Fermat grids

## Protocol · December 21, 2026

Let \(A=2^a,\ L=A/2,\ N=1+B^L\) with B even.
For any rational prime r coprime to N take the sum, with
multiplicity, of the exponents of \(r^{(q-1)/A}\) in base
\(B^{-1}\) at the prime divisors q of N. Could these
exponents detect compositeness before a full power?

Two prime-researchers proposed a trivial correction at two
and a cyclic Jacobi-sum formula for odd r. Their first
controls included 278 rational comparisons and 7,610
odd-place values with \(r\le127\). Freeze the following
parent checks before running the new driver.

* At a from 3 through 6 use all even B through 160, 160,
  64 and 32 respectively, and the repeated-prime control
  \(a=5,B=7536\). Use the [bounded small panel](gfn_conjugate_spin.py)
  through \(2^{16}\) and a proved prime residual. Report
  all unresolved rows. At every resolved row compare each
  odd prime through 43 coprime to N as well as every prime
  dividing B. Compare the two-axis to zero at \(a\ge4\)
  and require an exception at a=3. Count composites with
  nonzero individual contributions that cancel on base axes.
* Separately compare the tame formula to direct products in
  the simultaneous residue algebra at every residue except
  zeros of N for \(a=3,4,5,6\), odd primes through 43 and
  fresh primes 131, 137 and 193. Include split and nonsplit
  cases, all possible orders of the two-part and the
  failure count if the twist is dropped. Reject a single
  mismatch in any asserted identity. Use a second,
  single-order projection of the logarithm as a check on
  the shared cyclic table at a=24 for the same primes.
* These are exact identities, with no holdout ranking or
  target primality labels. Credit enrichment only if a
  necessary condition can reject inputs beyond the matched
  sieve. Separately price shortening the base-three order
  test when its full target is known.

## A rational numerator has no correction at two

Use \(K_a=\mathbb Q(\zeta_A)\), \(x_B=1-B\zeta_A\).
Write \(H_a(u,v)=\operatorname{Art}_v(u^{1/A})/u^{1/A}\)
in its dyadic completion, with arithmetic Frobenius.
The complete exponent defined above is the index in base
\(\zeta_A\) of the symbol of r on \((x_B)\). Indeed
\(\mathcal O_{K_a}/(x_B)=\mathbb Z/N\) by evaluation at
\(B^{-1}\). Each prime divisor q of N sees B of exact
order A, including when q divides N repeatedly.

For even nonzero B,
\[
 H_a(d,x_B)=1\quad
 \begin{cases}
 d\in\mathbb Z_2^\times & a\ge3,\\
 d\in\mathbb Q_2^\times & a\ge4 .
 \end{cases}
\]
This extends the [previous descent](gfn_rotated_signs.md)
to the unadjusted level when \(v_2(B)=1,2\).

First compare \(B'=5B\) with B. Let \(s=v_2(B)\) and
\[
 D_i=\frac{1-(B\zeta_A)^{2^i}}{1-(B'\zeta_A)^{2^i}}.
\]
Then \(v_2(D_i-1)=s2^i+2+i\) by lifting the exponent.
For \(1\le i<a\), set
\(\lambda_i=\exp(2^{-i}\log D_{i-1})\).
The depth of \(\lambda_i-1\) is
\(s2^{i-1}+1\ge i+1\). All rational d have even
valuation in \(K_a\) in uniformizer units. Thus by the
[unramified endpoint lemma](gfn_conjugate_spin.md#dyadic-precision-at-the-endpoint)
the pairing of d with \(\lambda_i\) at order \(2^i\)
is trivial. The pairing at order A belongs to
\(\mu_{A/2^i}\). The automorphism \(\sigma_i\) of
exponent \(1+A/2^i\) fixes this value and d, and negates
\(\zeta_A^{2^{i-1}}\). Equivariance allows replacement
of \(\lambda_i^2\) by
\(\lambda_i\sigma_i\lambda_i=\exp(2^{-i}\log D_i)\)
in the second slot. Starting from \(D_0\), the final
argument at \(i=a-1\) has depth \(sL+2\ge a+1\).
The endpoint lemma gives \(H_a(d,D_0)=1\).

The norm of \(D_0\) is \((1+B^L)/(1+(5B)^L)\),
one modulo \(2^{2a}\) since \(sL+a+1\ge2a\).
Local reciprocity on roots of unity therefore gives
\(H_a(\zeta_A,D_0)=1\). Divide the two Steinberg
identities \(H_a(B\zeta_A,x_B)=H_a(5B\zeta_A,x_{5B})=1\).
This forces \(H_a(5,x_{5B})=H_a(5,x_B)=1\).
Also \(H_a(-1,x_B)=H_a(\zeta_A,x_B)^{A/2}=1\) when
\(sL>a\), since the norm of \(x_B\) is \(1+B^L\).
The topological generators \(-1,5\) of \(\mathbb Z_2^\times\)
and continuity prove the first claim. The sign at a=2
can be nontrivial, as at \(B=6,N=37\).

For \(a\ge4\), \(sL\ge2a\) gives \(H_a(\zeta_A,x_B)=1\).
Steinberg now gives \(H_a(2,x_B)^s=1\), enough for odd s.
For \(s\ge2\) first replace B by \(2^s\) in the comparison
above. The odd quotient gives \(v_2(D_i-1)\ge s2^i+1+i\).
The intermediate depths are at least \(s2^{i-1}\ge i+1\)
and the final depth at least \(sL+1\), so the comparison
still holds. Write \(s=2^k t\) with t odd. The norm of
\(1-2^t\zeta_{2^{a+k}}\) down to \(K_a\) is \(x_{2^s}\).
Projection of the pairing gives
\[
 H_a(2,x_{2^s})=
 H_{a+k}(2,1-2^t\zeta_{2^{a+k}})^{2^k}=1
\]
by the odd case. This completes the rational assertion.

## The complete exponent at an odd prime

Let r be an odd prime coprime to N. By Hilbert reciprocity
and the preceding result, at \(a\ge3\) the answer is the
index \(T_a(u;r)\) of the product of the A-th residue symbols
of \(1-u\zeta_A\) over **all** places above r, with
\(u=B\bmod r\). At such a place \(H(r,x_B)\) is the inverse
of that residue symbol. At places over N we used \(H(r,x_B)\)
itself. This fixes the sign. In particular \(T_a(0;r)=0\).
At \(a\ge4\) the contribution of 2 vanishes directly by
the rational assertion and global reciprocity. **Every
component prime of B has zero aggregate**, regardless of
the primality of N. Individual summands need not vanish.

### Odd order at r

For a residue \(\beta\) of odd order h use an abstract root
\(\omega\) of order h in \(F=\mathbb Q(\omega)\), and the
place \(\lambda\mid r\) where \(\omega\mapsto\beta\).
Put \(V=\omega^L/(1+\omega^L)\). By finiteness of the
ideal class group choose \(k>0\) and
\((\gamma)=\lambda^k\). The compatible indices satisfy
\[
 kT_a(\beta;r)=\tfrac12
 \operatorname{Tr}_{F\otimes\mathbb Q_2/\mathbb Q_2}
 (V\log\gamma)\pmod A.
\]
For an even k one first obtains the identity at arbitrarily
high precision as follows. Set \(\omega_a=\omega\) and choose
\(\omega_{n+1}^2=\omega_n\) within the odd roots. With
\(z_n=\omega_n\zeta_{2^n}\) define \(S_n\) as the complete
\(2^n\)-symbol of \(1-z_n\) above \(\lambda\).
At a this is the desired tame product since \(F_\lambda=\mathbb Q_r\).
Norm compatibility gives \(S_{n+1}^2=S_n\), hence a single
index in \(\mathbb Z_2\). At all higher levels
\(\omega_n^{2^{n-1}}=\omega^L\).

For \(h>1\), \(1-z_n\) is a global unit since its conductor
has two distinct prime factors. The product formula writes
\(S_n^k\) as the product of \(H_n(1-z_n,\gamma)^{-1}\)
at the places above two. For \(b\ge a,\ j=b+4,\ n=b+j\)
use the [lifted Steinberg calculation](gfn_upper_unit.md#absolute-formula-by-lifting-the-local-pairing).
At each dyadic place remove the odd Teichmüller part of
\(\gamma\), leaving \(x\in1+2\mathcal O_{F_v}\) since
\(F_v\) is unramified. Put
\[
 w=z_n/(1-z_n),\qquad \Delta=x^{2^j}-1,\qquad y=1-w\Delta .
\]
Here w is a unit and \(v_2(\Delta)\ge j+1\).
The pairing of y and \(1+\Delta\) vanishes since both are
\(2^{j-2}\)-th powers and \(2(j-2)=n\). Steinberg gives
\(H_n(1-z_n,\gamma)^{-2^j}=H_n(y,z_n)\). Its exponent is
\((1-U^{-1})/2^n\) with U the local absolute norm of y,
by skew symmetry and the inverse norm action on dyadic roots.
The trace of integral elements down to \(F_v\) is divisible
by \(2^{n-1}\) from the cyclotomic power basis. Thus
\(v_2(\log U)\ge n+j\), \(U\equiv1\bmod4\), and
\(1-U^{-1}\equiv\log U\bmod 2^{2n}\). The expansion
\(\log y=-2^jw\log\gamma\bmod 2^{2j+1}\) is sufficient
after tracing. The conjugates of \(z_n\) over \(F_v\) have
polynomial \(X^{2^{n-1}}+\omega^L\), so differentiating
at one gives \(\operatorname{Tr}(w)=-2^{n-1}V\).
Sum the exponents over v, then divide by \(2^j\) to get
the identity modulo \(2^b\). Take \(b\ge a+v_2(k)\) before
division by k. For \(h=1\), take \(\gamma=r,k=1\).
Here \(1-z_n\) is a dyadic unit away from two and the
[uniformizer precision bounds](gfn_upper_unit.md) give
\[
 T_a(1;r)=\log(r)/4\bmod A .
\]

### Removing the class group calculation

For \(h>1\), write \(\chi(x)\) for the h-th root of unity
reducing to \(x^{(r-1)/h}\) at \(\lambda\). For \(0<i<h\) put
\[
 D_i=\sum_{x\in\mathbb F_r\setminus\{0,1\}}\chi(x(1-x))^{-i},
 \qquad C(i)=[(i\bmod h)>h/2].
\]
The Jacobi identity \(D_iD_{-i}=r\) holds because the
characters with exponents i and \(2i\) are both nontrivial.
This follows from the Gauss sum identity
\(J(\psi,\psi)=G(\psi)^2/G(\psi^2)\) and
\(|G(\psi)|=\sqrt r\) for nontrivial \(\psi\).
Reduction at \(\lambda\) gives \(\sum_x x^m(1-x)^m\)
with \(m=(h-i)(r-1)/h\). Only degree \(r-1\) can survive,
with nonzero coefficient exactly when \(2m\ge r-1\).
Since r splits in F the valuation is \(C(i)\). At
\(\sigma_s\lambda\), with \(\sigma_s\omega=\omega^s\),
the valuation is \(C(is^{-1})\).

Consequently \(D_i^k/\prod_s(\sigma_s\gamma)^{C(is^{-1})}\)
is a unit, where s runs over the units modulo h. Its product
with its conjugate is one since \(C(u)+C(-u)=1\) for nonzero
u modulo h and \(\operatorname{Norm}(\gamma)=r^k\).
Every complex embedding has absolute value one, so Kronecker's
theorem makes this unit torsion. Its 2-adic logarithm is zero.
Using \(V=1+\sum_{i=1}^{h-1}C(i)\omega^{Ai}\) by geometric
summation, reindexing the trace gives
\[
 \boxed{T_a(\beta;r)
  =\tfrac12\left(\log r+\sum_{i=1}^{h-1}\omega^{Ai}\log D_i\right)
       \pmod A.}
\]
Take the bracket modulo \(2A\) before halving. The trace
identity proves integrality of the result even at nonprincipal
places. All logarithms here use the 2-adic branch killing
torsion.

### One table for all odd parts

Write \(r-1=R H\) with H odd and R a power of two.
Choose \(\theta\) of order H and tabulate
\(\theta^{d(x)}=x^{(r-1)/H}\) on the small field. In
\(\mathbb Z_2[X]/(X^H-1)\) form
\[
 S=\sum_{i=0}^{H-1}X^i,\qquad
 J=\sum_{x\ne0,1}X^{-d(x(1-x))}+(2/H)S .
\]
The adjustment sets \(J(1)=r\). Every other component is a
Jacobi sum. If \(\beta=\theta^t\ne1\), put \(g=\gcd(t,H)\),
\(h=H/g\). The coefficient extraction formula is
\[
 T_a(\beta;r)=\tfrac h2
   \sum_{i\equiv-A(t/g)\bmod h}[X^i]\log J \pmod A .
\]
Indeed reduction modulo \(X^h-1\) identifies indices
modulo h. Relabeling exponents by \((t/g)^{-1}\bmod h\)
gives the character for \(\beta\). Finite Fourier inversion
at \(-A\bmod h\) yields the formula including \(J(1)\).

For fast evaluation, \(\sigma X=X^2\) is Frobenius on the
unramified algebra modulo two. From the Jacobi norms,
\(J^{-1}=(J(X^{-1})-R S)/r\). Thus
\(U=J^2\sigma(J^{-1})\equiv1\bmod2\).
With \(P=2A\), compute \(U^P\bmod P^2\). The log series
gives \(K=(U^P-1)/P\equiv\log U\bmod P\) since
\(U^P\equiv1\bmod2P\). Invert \(2-\sigma\) to obtain
\[
 \log J=-\sum_{j=0}^{a}2^j\sigma^{-(j+1)}K\bmod P .
\]
This takes \(a+1\) cyclic squarings plus the fixed setup
products and coefficient permutations. The physical check
recomputes each odd component in its own algebra with the
odd exponent \(2^{\operatorname{ord}_h(2)}-1\) to remove
residue torsion, followed by division of the log by that
exponent. It uses no Frobenius inversion.

### Even part of the residue order

For nonzero u write \(u=\beta\epsilon\) with \(\beta\)
of odd order and \(\epsilon\) of order Q a power of two.
For \(1<Q<A\) set \(c=A/Q\) and define \(e_s\bmod Q\) by
\[
 (1-\beta^c\epsilon^s)^{(r-1)/Q}=(\epsilon^s)^{e_s}
 \quad (s\text{ odd modulo }Q).
\]
Then
\[
 T_a(u;r)=T_a(\beta;r)+
 c\sum_{s\text{ odd mod }Q}(s-c)^{-1}e_s\bmod A .
\]
Choose a primitive A-th root \(\xi\) over the residue
field with \(\xi^c=\epsilon\). An embedding at r maps
\(\zeta_A\) to \(\xi^j\) for j odd modulo A, one per
multiplication-by-r orbit. Replacing u by its odd part
reindexes \(j'=j+c\), commuting with Frobenius because
\(r=1\bmod Q\). A symbol with exponent d in base
\(\xi^{j'}\) now contributes \(d\,j'/(j'-c)\).
Its correction only needs d modulo Q. Group \(j'\)
by \(s=j'\bmod Q\). Raising to c changes the character
to order Q, and taking residue-field norms multiplies
the arguments over the orbits. The product over all
\(j'\equiv s\) is \(1-\beta^c\epsilon^s\), giving \(e_s\).
When \(Q\ge A\) all places split, and direct arithmetic in
\(\mathbb F_r\) suffices. A zero of N was excluded at the
start. The already split case \(Q=A\) can occur with
nontrivial odd part.

## Arithmetic controls

The [driver](gfn_rational_axis.py) compares the formula to a
direct product in \(\mathbb F_r[Y]/(Y^L+1)\). For each
multiplication-by-r orbit of length f choose representative j
and multiply
\[
 (1-uY^j)^{((r^f-1)/A)(j^{-1}\bmod A)}.
\]
The result must equal the single monomial \(Y^{T_a(u;r)}\)
in every component. The 80 zeros from \(r\mid N\) were
excluded. The last column counts direct split fallbacks.

| a | Matches | Wrong without the twist for Q below A | Cases with \(Q<A<Q^2\) | \(Q\ge A\) |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 724 | 165 | 92 | 264 |
| 4 | 724 | 253 | 104 | 160 |
| 5 | 724 | 261 | 136 | 128 |
| 6 | 708 | 309 | 80 | 64 |

Separately, compute the symbol on the opposite side of
reciprocity, using powers modulo each q in the resolved
control panel. The driver prints each unresolved B. All
54 cases of an odd numerator dividing N were skipped.
Every one of the 1,949 coprime odd comparisons matched,
including 1,699 nonzero products. The 176 direct odd-part
logarithms agreed at the 24-bit target precision.

| a | Resolved | Composite | Repeated divisor | Unresolved | Nonzero two-axis |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 80 | 56 | 2 | 0 | 40 |
| 4 | 58 | 52 | 2 | 22 | 0 |
| 5 | 11 | 9 | 1 | 22 | 0 |
| 6 | 4 | 3 | 0 | 12 | 0 |

At \(a\ge4\), 153 base-axis products vanished, with at
least one nonzero individual summand on 63 of 64 composites.
At a=3 the two-axis fails already at \(B=2,N=17\).
An independent direct field calculation by a prime-researcher
covered 7,610 tame products including 2,956 requiring a twist.
A separate check on 98 inputs at a=2 through 5 matched the
98 signs, 98 two-axis values including low-order corrections,
and 82 coprime five-axis values. Those checks include the
small orders used to identify the exceptions.

For a fixed r the resulting symbol carries only information
in \(B\bmod r\). For multiple r the residues together can
identify an entire input. This alone gives no empirical
upper bound on prediction using residues. The vanishing
on base factors is stronger. It rules out using any
nonzero aggregate there to eliminate an additional candidate.
The [formal product test](gfn_symbol_product.md) can specialize
to the all-zero base row.

## A shorter exact endpoint

Take B coprime to three. At r=3 the only possible residues
are \(1,-1\), and conjugation by \(1+L\) takes the first
symbol to the second. Thus every prime N satisfies
\[
 3^{(N-1)/A}=Z=B^{-e}\pmod N,\qquad
 e=\frac{\log 3}{4}
 \begin{cases}1&B=1\bmod3,\\1+L&B=-1\bmod3\end{cases}
 \pmod A .
\]
At \(a=24\) the respective odd exponents are 10,795,581
and 2,406,973. These also follow by the
[earlier orientation](gfn_early_sign.md) where applicable.
The new result handles shift one and two at the original
order, saving two and one further squares relative to the
[adjusted orientation](gfn_rotated_signs.md).

Use the same \(W=\prod w_r\) as in the [complete order
proof](gfn_symmetric_carry.md). For \(M=N-1\) compute
\(H=3^{M/(A W)}\) and require
\[
 H^W=Z,\qquad H^{W/w_r}\ne Z^{w_r^{-1}\bmod A}
 \quad\text{for every tested r}.
\]
A wrong full value excludes primality. A side equality
leaves the same unresolved case as before. In fact \(Z^L=-1\)
holds for every candidate. Given the full value, a leaf
\(Y=H^{W/w_r}\) satisfies \(Y^L=-1\) exactly when
\(Y^A=1\). In that case \(Y=Z^{w_r^{-1}\bmod A}\)
because \(Y^{w_r}=Z\). Thus a complete pass implies the
old sign and all the old side inequalities. An old complete
pass proves primality, hence the new full value and the
same side decisions. This proves equality of the two sets
of certificates. Keep the independent replay on the old
exponent.

With radix \(B^k\) for \(k=2,4\), reduce the target exponent
\(j=-e u\bmod A\), \(u=1\) or \(w_r^{-1}\bmod A\).
Only digit \(\lfloor(j\bmod L)/k\rfloor\) is nonzero,
with value \((-1)^{\lfloor j/L\rfloor}B^{j\bmod k}\).
This fits the signed comparison bound. Each of the three
copies still pays for its tree, conversions, comparisons
and control time. The long chain saves 23 plain squares
once. A prime-researcher checked all 140 candidates at
a=4 through 8, even B through 82 coprime to three,
\(W=\operatorname{rad}(\operatorname{oddpart}(B))\),
against both packings, direct powers and FLINT. All six
primes passed, with both decisions equal throughout.
Multiplying H by \(B^{2(W^{-1}\bmod A)}\) at each prime
preserved the old sign and failed the new target.

At the [peak plain price](gfn_phase_transfer.md) of
6.1468673 ms, this is at most .1413779479 s per initial
test or 2.706 T4-days for 1,653,856 slots, .00000648%
of the nominal budget before comparison changes. This
fits inside the earlier 47-square ceiling. Retain the
full original 50% bill, with no timing or ranking credit.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rational_axis.py
~~~

One low-priority M4 thread used .46 CPU / .48 wall seconds,
peak RSS 38,502,400 bytes. Independent reported controls
used .31 and 1.03 CPU seconds for the tame formula, .02
for corrected rational controls and .12 for endpoint tests.
No GPU, cloud, physical prime labels or proof of a target.


