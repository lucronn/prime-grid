# Isolating a single Mersenne endpoint with 7-torsion

Let \(r=p-2=2h+1,\ q=2^r\) and \(N_t=4q-t^2\). Write
\(b(n)=\tau(n)/2\bmod2\) for \(n\equiv7\bmod8\). The goal is the
single bit \(b(N_1)=b(2^p-1)\). The [ordinary transfer](unit.md)
isolates this bit at precision \(D_*=2^h\).

* For \(p=337223773\), a nine-state weight and nine small divisor
  certificates isolate the same bit at \(D=D_*/16=2^{168611881}\).
* For \(p=332268407\), ten small divisor certificates suffice with
  the ordinary transfer at \(D=D_*/8=2^{166134199}\).

These are exact reductions in the required precision. Computing the
remaining series at either exponent is still infeasible by explicit
expansion. An odd bit permits a prime times a square and requires an
independent primality proof.

## The weight on a trace

For each nonzero field element \(a\) take the curve with \(j=1/a\).
Its trace \(t\equiv1\bmod4\) is the one used by the [field sum](proof.md).
That construction uses \(j=1/a^2\), which gives the same trace after
squaring the coefficients. Write \(\pi\) for Frobenius and
\(c=t^2/q\bmod7\). Since 2 is a square modulo 7, \(c\in\{0,1,2,4\}\).
The weight below keeps precisely the curves whose Frobenius permutation
of the eight lines in \(E[7]\) has order a power of two, including one.
The total weighted parity at trace \(t\) is

\[
 b^{(7)}_t=
 \begin{cases}
 b(N_t),& c=0,2,\\
 0,& c=1,\\
 b(N_t/49),& c=4,\quad 49\mid N_t,\\
 0,& c=4,\quad 49\nmid N_t.
 \end{cases}
\]

Indeed the characteristic polynomial on 7-torsion is
\(X^2-tX+q\). For distinct eigenvalues their ratio \(\xi\) satisfies
\(\xi+\xi^{-1}=c-2\). Thus the projective orders at \(c=0,1,2\)
are respectively 2, 3 and 4. At \(c=4\) the action is scalar or
has projective order 7.

For this last case take \(k\) with \(2k\equiv t\bmod7\). Frobenius
is scalar precisely when \((\pi-k)/7\) belongs to the endomorphism
ring. This follows by factoring through the separable quotient by
\(E[7]\). The element has trace \((t-2k)/7\) and norm
\((N_t+(t-2k)^2)/196\), so integrality requires and suffices for
\(49\mid N_t\). In that case the generated order has discriminant
\(-N_t/49\). In the ordinary Deuring sum, retaining the endomorphism
orders containing this order gives precisely
\(\sum_{d^2\mid N_t/49} h(-N_t/(49d^2))\). Its parity is \(b(N_t/49)\)
by the same genus argument as in the field sum.

## Derivation of the degree-eight fiber

Work over an algebraic closure of characteristic two at \(j\ne0\).
For a point \(P\) of order seven, move \(P\) to the origin and
its tangent to \(Y=0\). The coefficients \(a_3,a_2\) in the resulting
Weierstrass equation are nonzero by smoothness and because \(P\) is
not a flex. Rescaling by \(a_3/a_2\) makes these coefficients equal,
giving the unique Tate normal form
\[
 Y^2+(1+c_0)XY+bY=X^3+bX^2 .
\]
The chord and tangent law gives \(2P=(b,bc_0)\),
\(3P=(c_0,b+c_0)\) and \(X(4P)=b(b+c_0)/c_0^2\).
Here \(c_0\ne0\) since \(3P\ne\pm P\). Equating the coordinates
of \(4P\) and \(-3P\) gives \(c_0=u(u+1)\), \(b=u c_0\) for
\(u=b/c_0\). Direct substitution into the discriminant and \(j\) formulas
gives
\[
 \Delta=[u(u+1)]^7(u^3+u+1),\qquad
 j=(u^2+u+1)^{12}/\Delta.
\]
The ratio \(u=(X(2P)-X(P))/(X(3P)-X(P))\) is unchanged by sign,
and doubling the generator sends \(u\) to \((u+1)/u\).
The degree-three invariant \(x=(u^3+u+1)/(u(u+1))\) therefore gives
\[
 j=(x^2+x+1)^4/x,\qquad x^8+x^4+jx+1=0 .
\]
For \(j\ne0\) the automorphisms are just the two signs. Each line
supplies three distinct generator pairs, distinguished by the unique
normal form. The degree-three invariant can identify only those three.
The eight distinct values therefore exhaust the separable polynomial's
roots. The construction commutes with Frobenius.

## Three states and the order-seven correction

The eight roots form an affine space over the three-dimensional
binary vector space \(V\) of roots of \(x^8+x^4+x/a=0\).
For a basis of \(V\), let \(P\) have columns \((x,x^2,x^4)^t\).
It is invertible, since a nonzero binary-linear polynomial of degree
at most four cannot vanish on all eight roots. Squaring entrywise gives
\[
 P^{[2]}=
 \begin{pmatrix}0&1&0\\0&0&1\\1/a&0&1\end{pmatrix}P,
 \qquad
 L(a)=\begin{pmatrix}0&a&a\\1&0&0\\0&1&0\end{pmatrix}
\]
where \(L\) is the inverse of the displayed matrix. Thus
\(A=L(a)L(a^2)\cdots L(a^{2^{r-1}})\) is conjugate to inverse
Frobenius on \(V\). The translation subgroup of the affine group
has exponent two, so the odd part of the order of \(A\) equals that
of the permutation on the eight roots.

For 2-power order both \(\operatorname{tr}(A)\) and
\(\operatorname{tr}(A^{-1})\) equal 1. For order three their values
are both zero, from the three cube roots of unity. At order seven
the two characteristic polynomials are \(X^3+X+1\) and
\(X^3+X^2+1\), so just one trace is zero. A single three-state trace
therefore depends on the orientation at ramification. Use instead
\[
 P_7(X)=L(X)\otimes\wedge^2 L(X),\qquad
 \wedge^2 L(X)=\begin{pmatrix}X&X&0\\0&0&X\\1&0&0\end{pmatrix}.
\]
The trace of the cyclic product of these nine-state matrices is
\(\operatorname{tr}(A)\operatorname{tr}(A^{-1})\), since
\(\det A=1\). This implements the desired weight. At \(a=0\)
the product has trace zero by nilpotence.

## Carry transfer and cost

Use the same product \(Q(x,v)\), logarithm \(W\) and Artin–Hasse
series \(E\) as in the [single-bit calculation](unit.md). For positive
carries use the blocks
\[
 M^{(7)}_{ij}=v^j[x^{2j-i}]\, Q(x,v)P_7(x/v).
\]
Each exponent \(e\) from \(P_7\) adds \(e\) to the local field digit
and zero to the series degree. The carry condition restores the
correct total degree because the sum of the digits equals the sum
of the outgoing carries. A digit with \(e=2\) requires \(j\ge2\),
so all entries have nonnegative degree. No closed path has all
digits zero, since the constant part of \(L\) is strictly triangular.
Consequently the positive carry cycles count exactly the surviving
terms of the field sum, including the zero weight at \(a=0\).
In the notation \(D=2^K\) the desired weighted parity is
\[
 \sum_{\substack{|t|<2\sqrt q\\t\equiv1\bmod4D}} b^{(7)}_t
 =
 \sum_{j=0}^K [v^{D-2^j}]\operatorname{tr}((M^{(7)})^r)
 \pmod2 .
\]
The residue calculation is the same as for the ordinary field sum,
with the full degree included in the blocks.

Each block column \(j\) has valuation at least \(j-2\).
Thus \(9(D+1)\) scalar states suffice. There are 16 nonzero monomial
transitions per block before multiplication by \(Q\).
For the leading exponent this dimension is asymptotically \(9/16\)
of the original \(D_*-r\), and the series precision is one sixteenth.
These counts describe a truncation and leave actual runtime dependent
on the matrix algorithm.

## Explicit endpoint certificates

Set \(K=h-d\). The competing traces are \(t=1+m2^{K+2}\) with
\(0<|m|\le\lfloor\sqrt{2^{2d-1}}\rfloor\). Indeed after dividing the
Hasse inequality by \(2^{K+2}\), the shift \(2^{-K-2}\) is smaller
than the distance from \(\sqrt{2^{2d-1}}\) to any integer here.
For a divisor certificate \((\ell,b)\), evaluate the relevant
integer \(n\) modulo \(\ell^2\) and \(b\) by modular powers of two.
In every row \(v_\ell(n)=1\), and \(n/\ell\) is a nonsquare modulo
\(b\). Thus the divisor count of \(n\) is a multiple of four.
[Recorded residues](torsion.json)

At \(p=337223773\), take \(d=4\). The target has \(q=4\bmod7\)
and \(c=2\), hence its weight is the original bit. Of the 22 other
traces, offsets \(-10,-6,-3,1,4,8,11\) have projective order three,
and \(-11,-4,2,3,9,10\) have order seven since \(7\parallel N_t\).
Use \(n=N_t\) in the nine remaining rows except at \(-5\) where
\(n=N_t/49\).

| \(m\) | −9 | −8 | −7 | −5 | −2 | −1 | 5 | 6 | 7 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| \(\ell\) | 359 | 41 | 23 | 47 | 31 | 17 | 17 | 3257 | 3049 |
| \(b\) | 3 | 8 | 3 | 5 | 3 | 8 | 8 | 8 | 8 |

At \(p=332268407\), take \(d=3\) with the ordinary transfer, \(n=N_t\).

| \(m\) | −5 | −4 | −3 | −2 | −1 | 1 | 2 | 3 | 4 | 5 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| \(\ell\) | 2447 | 3761 | 7 | 17 | 71 | 7 | 367 | 1783 | 7 | 673 |
| \(b\) | 19 | 8 | 11 | 8 | 3 | 3 | 7 | 5 | 3 | 8 |

## Independent controls

The [checker](torsion.py) uses Walsh sums to obtain all traces at
\(r=9,11,13,15\). It independently counts the degree-eight fiber roots
and multiplies the three-state matrices for every nonzero field element.
All 43,516 element weights and 340 trace parities agree, including
14 discriminants divisible by 49. The uncorrected three-state trace
gave a different parity for 36 trace classes. The nine-state carry
calculation matches all 128 coefficients of the four series through
degree 31, and all 12 zero-class extractions at \(D=8,16,32\).
The two large candidate checks use small modular powers only.

    rtk proxy nice -n 19 python3 -B torsion.py
