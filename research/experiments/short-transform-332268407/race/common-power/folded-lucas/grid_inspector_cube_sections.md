# Sections on the screened Boolean grid

For the actual choices of the 27 multipliers, the ternary coefficient
test needs at least **1,350 independent columns** if a single linear
representation handles every index up to the one requested. The
mod-nine version needs at least **440**. Both results apply to the
yes/no test itself over any field. Even restricting the rows to agree
with the requested index modulo \(51\cdot2^{2232}\) suffices.

A second result concerns a modular change of variable for whole
sections. A single nonzero weighted sum involving all 27 coordinates
has algebraic degree **\(\prod_i r_i^4\)**, a 244,100-bit integer,
over the field specified below. Neither result measures the cost of
computing just the final row. No actual terminal coefficient was
determined by these constructions.

[Replay](grid_inspector_cube_sections.py) · [Grid](grid_inspector_union.md) ·
[Triangular identity](grid_inspector_signedsmall.md) · [Screen](grid_inspector_prune.md)

## Multiplying an index

Let \(F(q)=\psi(q)^2=\sum b_n q^n\), where
\(\psi(q)=\sum_{j\ge0}q^{j(j+1)/2}\). Write
\[
 R_A=V_A^4,\qquad G_A=U_{R_A}F=\sum_{m\ge0}b_{mR_A}q^m,\qquad
 M=1024B^4 .
\]
Adding coordinate i applies \(U_{r_i^4}\) to the section. In general
\(b_n=\sum_{d\mid4n+1}\chi_{-4}(d)\), by the two-square theorem.
At \(m=M\), \(4mR_A+1=N_A\) and all prime factors are 1 modulo eight,
so the coefficient equals the divisor count. The tests ask if the
coefficient is 2 modulo 3 or 9 respectively.

## A finite distinguishability result

The replay takes masks of weight at most four, in increasing weight
and lexicographic order of the selected indices, keeping the first
1,350 that survive through 2,277,377. They include every coordinate.
Use all 1,350 for modulus 3, the first 440 for modulus 9. Put e equal
to 6 or 18 respectively, and write h for the number of columns.
For each selected column A construct a positive integer \(m<M\)
so that
\[
 b_{mR_A}=2\bmod(e/2),\qquad b_{mR_C}=0
             \quad\text{for all earlier columns C in the order below}.
\]
Thus the equality indicators give a triangular matrix with unit
diagonal. Its rank is h. This lower bound applies to any decomposition
of the prefix table into products of functions of m and functions of A.
The auxiliary rows below are indices in the section streams. They need
not be fourth powers or pass the terminal grid's trial screen.

**Ordering.** Put \(r_i=1+2^{2220+2i}17a_i\) as on the grid.
Compare masks at their lowest differing bit i. When \(a_i=1\bmod4\)
place the set bit first. Otherwise place it last. For A later than C,
let \(g=\gcd(R_A,R_C)\), \(a=R_A/g,\ b=R_C/g\). Then
\[
 \delta=\nu_2(a-b)=2222+2i,\qquad (a-b)/2^\delta=3\bmod4 .
\]
Indeed the first term of \(r_i^4-1\) after division by \(2^\delta\)
is \(17a_i\), and all higher positions contribute multiples of four.

**Diagonal.** Choose for each A a prime
\(2277377<c<2^{22}\) with \(c=17\bmod24\), a nonsquare modulo 17
and a quadratic residue at every \(r_i\) in A. The replay found
one for each mask by reciprocity, using primes through 2,297,369.
Seek \(1+4mR_A=cT^e\). Its character divisor sum is 2 modulo \(e/2\):
split primes contribute their exponent plus one, inert primes have
even exponent and contribute one. This also works when c divides T.

Impose \(m=M\bmod 51\cdot 2^{2232}\) by first solving
\[
 cT^e=1+4MR_A\bmod H,\qquad H=51\cdot2^{2234}R_A .
\]
At each \(r_i^4\) a solution exists since \(r_i=2\bmod3\) and
the e-th powers of units are the squares. At 17 the right hand
side is 5, also a nonsquare, so their quotient is a square.
At 3 both c and the right hand side are 2. At the power of two
the quotient is 1 modulo eight, hence a square. Cubing is bijective
on the unit groups at 17 and the power of two. Fix one solution
class modulo H. Here \(M=1024\bmod 2^{2232}\) and \(M=1\bmod51\).

**Simultaneous zeros.** Take \(k=380\) for \(e=6\) and \(k=127\)
for \(e=18\). Choose \(z=2^k j\) for a single \(1\le j\le2^{16}\)
prime to 51. At each earlier C form
\[
 D_C=(a+(cz^e-1)b)/2^\delta,\qquad L=\prod_{C<A}D_C .
\]
The positive odd integers \(D_C\) are 3 modulo four since
\(ek\ge\delta+2\). Their numerators are units at 3 and 17 by
\(a=b=1\bmod51\). Choose j so all are also coprime to \(R_A\).
For each earlier C and each prime in A the numerator polynomial
in j is either a nonzero constant or has degree e with nonzero
leading coefficient, by coprimality of a and b. These primes exceed
the j range. At most \(4e(h-1)\) choices are forbidden, fewer than
the number prime to 51.

Now set \(T=z+L(w+Hs)\), choosing \(0\le w<H\) to realize the
diagonal class. Then
\[
 1+4mR_C=\frac{a+(cT^e-1)b}{a}
\]
contains \(D_C\). We need \(D_C\) coprime to the remaining quotient.
For each prime p of L at most one residue of s modulo p needs
to be avoided across **all** C. Indeed if p occurs in more than one
\(D_C\), the correction to the numerator is divisible by L, so it
cannot increase any of their individual p-adic valuations. Otherwise
p belongs to one \(D_C\). After division by \(D_C\) the numerator
at p is
\[
  2^\delta + ecz^{e-1} b (L/D_C)(w+Hs)\pmod p .
\]
This affine expression is either a nonzero constant or has one root.
A coprime divisor 3 modulo four forces a prime 3 modulo four to odd
exponent, hence forces \(b_{mR_C}=0\).

**Size.** With \(\omega\) distinct primes of L, inclusion–exclusion
leaves a valid \(1\le s\le 2^{2\omega+1}\). The expected main term
from complete residue classes is at least \(2^{2\omega+1}2^{-\omega}\)
and the total rounding error at most \(2^\omega\).
The replay uses \(a,b,R_A<2^{36624}\), the bound
\(D_C<2^{36624+22+e(k+16)+1-2222}\), and
\(\omega\le82025+\lfloor\log_2(L)/20\rfloor\), splitting primes at
\(2^{20}\). It obtains the following upper bounds in bits.

| e | h | \(D_C\) | L | T | \(cT^e\) |
|---:|---:|---:|---:|---:|---:|
| 6 | 1,350 | 36,801 | 49,644,549 | 54,811,919 | 328,871,536 |
| 18 | 440 | 36,999 | 16,242,561 | 18,069,733 | 325,255,216 |

Both bounds fit since \(M>2^{332192814}\). The replay also checks
three small streams against direct triangular pairs and two-square
counts. Two reduced four-column matrices use the same CRT construction,
with their diagonal primes chosen congruent to one modulo every
\(4R_A\). All twelve off-diagonal coprimality checks passed.

## What a modular change of variable would need

Work now in characteristic three. In an algebraic closure of the
formal Laurent field, let K be the algebraic closure there of the
field generated by the modular invariant \(j(q)\) over the algebraic
constants. Then q is transcendental over K. The
[shifted eta argument](grid_record_eta.md) applies with
\(E_4=1\bmod3\): if q were algebraic over K, then \(j\), hence
\(\Delta=1/j\) and Euler's product would be algebraic over the
rational functions in q. Euler's pentagonal support contradicts
Christol's theorem by unbounded gaps and successive ratios tending
to one.

For any positive r from the grid,
\[
            H_r=q^{1/(4r)}(U_rF)(q)\ \in K.
\]
Indeed project \(\theta(q)^2/4\) onto exponents 1 modulo \(4r\)
and substitute \(q^{1/(4r)}\). This gives the stated series by
the two-square theorem. In characteristic zero the projection is
a finite combination of translates of a weight-one form. Rational
rescaling still gives a modular form on a finite-index congruence
subgroup. Its fourth power divided by \(E_4\) is algebraic over j.
The series has rational coefficients integral at three, so an
integer polynomial relation made primitive before reduction survives
modulo three. The argument uses the same rational dependence step
as the shifted eta calculation.

Grant the initial series F as well as K and q. This gives the field
\(K(q^{1/4})\) since \(H_1\ne0\). Let \(R=\prod_i r_i^4\) and
\(u=q^{1/(4R)}\). Then
\[
                 G_A=H_{R_A}\,u^{-R/R_A}.
\]
The extension obtained by adjoining u has degree R by transcendence
and is cyclic since \(3\nmid R\). The displayed monomials have
distinct exponents modulo R, so all section streams are linearly
independent over the granted field. The degree of any sum with
nonzero weights from that field is exactly the least common multiple
of the \(R_A\) in its support: a conjugation \(u\mapsto\zeta u\)
fixes the sum precisely when it fixes every term. In particular the
sum over the 1,350 screened columns already has degree R. This degree
bounds the field needed to contain a complete section sum, while a
short formula can still specify an element of high degree.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_cube_sections.py
~~~
