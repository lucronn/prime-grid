# Exact degree of the binary series for the 52-bit calculation

There is a cyclic field extension of degree **exactly**
\(4^r=2^{332192804}\) for the full congruence section in the
[52-bit construction](proth_eta.md). The apparently separate towers
for \(q\) and \(q^9\) coincide over a simple base. All \(4^r\)
conjugates of the section form a normal basis. Their sum collapses
to a polynomial with two terms.

This excludes a shortcut that keeps all the series inside one
fixed finite extension of the base, even with unrestricted
Frobenius roots. A short program can specify a high-degree field.
The degree gives no runtime lower bound for calculating 52 isolated
coefficients. [Finite checks](proth_eta_field.py)

## One parameter for the base

Use \(k=\overline{\mathbf F}_2\). All infinite sums are formal series.
Define
\[
 t=\sum_{x>0,\ x\ {\rm odd}} q^{x^2},\quad t_j=t(q^j),\quad
 W=\sum_{x>0,\ 3\nmid x}q^{x^2},\quad K=k(W).
\]
Write \(U=W+W^4=t+t_9\) for the odd coordinates prime to 3
and \(V=W^4\) for the even coordinates prime to 3. We have
\[
 t_3=U^3,\quad t=U(1+W)^8,\quad t_9=UW^8.
\]

To see this, first prove \(t t_3=(t+t_3)^4\). For positive odd
\(x,y\) choose the sign of \(y\) making \(x=y\bmod4\). The variables
\(a=(x+3y)/4,\ b=(x-y)/4\) have opposite parity and
\(x^2+3y^2=4(a^2+3b^2)\). Conversely such \(a,b\) modulo simultaneous
sign determine the original pair by \(x=a+3b,\ y=a-b\).
If both are nonzero, changing just one sign pairs off the terms.
The axes give the two fourth powers. Substitute \(q^3\) as well and
add the equations to obtain \(U^4=Ut_3\). Now \(z=t/U\) satisfies
\(z^4+z=U^8\) with constant term 1. The unique such series is
\((1+W)^8\).

## The cyclic tower

Let \(m=3+2r,\ s=m-1\). At any level \(j\ge1\) put
\[
 Z_{j,a}=\sum_{n\in\mathbb Z,\ n=a\bmod 2^j}q^{n^2},
 \qquad Y_j=Z_{j,1}.
\]
Indices are taken up to sign. We have \(Y_1=0,\ Y_2=t\). At
\(j\ge3\), writing \(L=2^{j-1}, c=(a+b)/2,d=(a-b)/2\) for odd
\(a,b\), the change to half-sum and half-difference gives
\[
 Z_{j,a}Z_{j,b}=(Z_{j,c}Z_{j,d})^2+
                    (Z_{j,c+L}Z_{j,d+L})^2.
\]
In particular \(a=1,b=1+L\) gives
\[
 Y_j^2+Y_{j-1}Y_j
 =t^{2^{2j-3}}(Y_{j-1}+Y_{j-2})^2. \tag{1}
\]
The two even-index identities used here are
\(Z_{j,2a}=Z_{j-1,a}^4\) and \(Z_{j,\pm 2^{j-2}}=t^{4^{j-2}}\).

Over \(k(t)\) the tower through \(j\) has cyclic degree
\(2^{j-2}\), with generator \(a\mapsto5a\). The same proof holds
over \(K\) for the \(q\) tower. Here are details of the degree argument.

* At \(j=3\), dividing (1) by \(t^2\) gives \(x^2+x=t^8\).
  Adding \(t^4+t^2+t\) to \(x\) reduces the right hand side to \(t\).
  Over \(K\) the right hand side \(W+W^4+W^9+W^{12}\) reduces to
  \(W^9+W^3\) modulo terms \(f^2+f\). A pole of odd order is
  impossible for \(f^2+f\), proving irreducibility over either base.
  The two roots exchange \(Y_3\) and \(Z_{3,5}\).
* At each new level, all \(Z_{j,a}\) lie in the field obtained by
  adjoining \(Y_j\). Use the product formula with \(b=1\), increasing
  odd \(a\) from 3 to \(L-1\). The indices \(c,d\) are smaller,
  even indices reduce to the previous level and
  \(Z_{j,c+L}=Z_{j,c}+Z_{j-1,c}\). Divide by \(Y_j\).
* For \(j\ge4\), extend the preceding generator to an embedding
  of the new field. The transformed quadratic has roots
  \(Z_{j,5}, Z_{j,5+L}\), by the same product formula with
  \(a=5,b=5+L\). The embedding therefore maps into the field
  itself. The recursion with \(b=1\) shows that it multiplies all
  indices by \(u=5\) or \(5+L\), respectively. Both choices
  are 5 modulo 8, with order \(2^{j-2}\) modulo \(2^j\) up to
  sign, by repeated squaring. Distinct odd classes up to sign give
  different series. This realizes the degree upper bound from (1).

## The two towers move together

Let \(Z'_{s,a}=Z_{s,a}(q^9)\) and adjoin both towers to \(K\),
giving \(E\). Each tower is Galois over its original base, and after
base extension its automorphisms form a subgroup of the original
cyclic group. Thus an automorphism \(g\) of \(E/K\) acts by a pair
of multipliers \((u,v)\). The first projection is surjective by (1).

For a primitive cube root \(\omega\), the substitution
\(R:q\mapsto\omega q\) preserves \(K\), sending \(W\) to \(\omega W\).
It fixes the primed series, and for odd \(a\), with
\(b=3^{-1}a\bmod 2^s\),
\[
 R Z_{s,a}=\omega Z_{s,a}+(1+\omega) Z'_{s,b}.
\]
This follows by separating the multiples of 3. Hence
\(RgR^{-1}=(u',v)\) for some \(u'\). Applying \(Rg=(RgR^{-1})R\)
to \(Z_{s,a}\) gives
\[
 \omega Z_{s,ua}+(1+\omega)Z'_{s,ub}
 =\omega Z_{s,u'a}+(1+\omega)Z'_{s,vb}.
\]
All four series are binary, and \(\omega,1+\omega\) are independent
over \(\mathbf F_2\). Therefore \(u=u'=v\) up to sign.
Both towers give the same field over \(K\), of degree \(2^{s-2}=4^r\).

## The section generates the field

Let \(H_r\) be the part of \(UV\) on exponents \(1\bmod 2^m\).
This imposes \(n=17\bmod24\) because both coordinates are prime
to 3 and one is odd. In the notation of the original calculation
\[
 H_r(q)=q^{1+16\cdot4^r}G_r(q^{24\cdot4^r}).
\]
For an odd square residue \(b=a^2\bmod2^m\), the part of \(U\)
at \(b\) is \(Z_{s,a}+Z'_{s,3^{-1}a}\). The parts of
\(V=\sum_{j\ge1}U^{4^j}\) are obtained by the same splitting.
Only finitely many powers contribute away from residue zero, and
the part at zero follows by subtraction from \(V\in K\).
Thus \(H_r\in E\). Multiplication of both tower indices by \(u\)
sends it to the part of \(UV\) on \(u^2\bmod2^m\).
These residues run once through all classes \(1\bmod8\).
Their sum is
\[
 \operatorname{Tr}_{E/K}H_r=U W^{16}=W^{17}+W^{20}.
\]
Indeed an even coordinate accompanying an odd square to give
\(1\bmod8\) must be divisible by four.

The trace is nonzero. For a generator \(\sigma\) and \(M=4^r\),
the operator \((\sigma+1)^{M-1}\) is the trace, whereas
\((\sigma+1)^M=0\). Hence \(H_r\) has a cyclic span of dimension
\(M\). Its conjugates form a basis over \(K\). In particular its
separable degree is exactly \(M\).

## Returning to the normalized series

The base can also include the indeterminate \(q\). To check this,
suppose \(t\) were algebraic over \(k(q)\). Then finitely many
\(t^{2^i}\) would have a nonzero linear relation over \(k[q]\).
Choose one term \(q^a t^{2^i}\) after collecting equal terms.
An exponent \(a+2^i n^2\) with \(n>0\) odd can be isolated from
all others. Terms with the same \(a\) and different \(i\) have
different 2-adic valuations after removal of \(a\). For each other
shift \(b\), take a fresh odd prime dividing \(2^i n^2+a-b\)
at a simple root. Such primes exist by putting \(n=(a-b)D\)
with \(D\) divisible by 2, by \(a-b\) and by all excluded primes,
and taking a prime factor of \(1+2^i(a-b)D^2\) for sufficiently
large \(D\). Lift the root to make the valuation exactly one, and
combine all these requirements with oddness by CRT. The coefficient
cannot cancel, a contradiction. Thus \(q\) is transcendental over
\(k(t)\), and also over its finite extensions here.

Over the perfect closure of \(K(q)\) the separable degree is
preserved. The displayed change of variable for \(H_r\) shows
that \(G_r(q^{24})\) has degree \(4^r\) over that perfect closure.
Since \(t(q^{24})=t_3^8\in K\), replacing \(q\) by \(q^{24}\)
shows that \(G_r(q)\) has separable degree at least \(4^r\)
over \(k(q,t)\). The same holds for \(P_r=E_1G_r\).
Indeed \(E_1^{24}=t/q\) by Jacobi and Frobenius. After the
substitution and perfect closure, adjoining the factor costs at
most a cubic root, of degree 1 or 3 since \(k\) contains cube
roots of unity. This is disjoint from the cyclic 2-extension.
Multiplying or dividing by the fixed rational decoder polynomial
also preserves the bound.

## Finite checks

The [replay](proth_eta_field.py) checks 797 addition identities with
a cutoff of 131,072. At \(r=1,2,3,4\) it constructs all 4, 16, 64
and 256 conjugates using the common multiplier on both coordinates.
Each matches direct divisor parity in its residue class. The four
traces have the same 1,772 nonzero coefficients through the cutoff.
The finite checks illustrate the formulas. The degree proof above
applies at every depth.

```sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_field.py
```
