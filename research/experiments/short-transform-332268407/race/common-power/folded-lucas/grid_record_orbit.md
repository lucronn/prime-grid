# A squaring-orbit certificate with half the coefficients

For the [signed divisor families](grid_record_divisors.md), let
\(P=2^p-1\) be a known prime and \(N=1\bmod P\) an odd input.
Assume \(p\ge5\) and that no proper divisor greater than one of
\(N\) is \(2^i\bmod P\), \(0\le i<p\). This includes the
[two 123,072,962-digit labels](grid_seven_record.md).

A degree-\(p\) orbit can be verified using one polynomial identity
and binary powering of a substitution. At \(p=136279841\) the latter
takes **27 modular compositions and 13 ordinary modular polynomial
squares**. Only \((p-1)/2\) coefficients need be supplied. For the
two large labels, packing those 68,139,920 residues at 408,839,529
bits each still takes **3,482,286,599,862,210 bytes**. Even one
full intermediate polynomial takes about 6.96 decimal PB.
A scalar witness for these same inputs occupies about 51.1 MB.

The tests below build the orbit from a known root, so generating
the root efficiently remains open. Each composition acts on whole
polynomials, and its cost depends on the composition algorithm.
These operation counts concern the polynomial verifier.

[Replay](grid_record_orbit.py) · [Scalar witness costs](grid_record_powers.md)

## The two checks

Work in \((\mathbf Z/N)[X]\). Require a monic \(F\) of degree \(p\)
with \(F(0)=-1\), \(\gcd(F(1),N)=1\), and
\[
                F(X^2)=-F(X)F(-X).                            \tag{1}
\]
Then substitution \(S:X\mapsto X^2\) is well defined in the quotient
by \(F\), since it maps every multiple of \(F\) to a multiple of \(F\).
The second check is
\[
                            S^p(X)=X.                          \tag{2}
\]
Starting with \(G=X^2\), scan the bits of \(p\) after its top one.
At each bit replace \(G\) by \(G(G(X))\bmod F\). For a set bit also
replace \(G\) by \(G^2\bmod F\). If the previous prefix was \(m\),
the composition takes \(S^m\) to \(S^{2m}\) and the square advances
one more step. Equation (1) justifies discarding multiples of \(F\)
inside compositions.

Equation (2) says \(X^{2^p}=X\bmod F\). Since \(X\) and \(X-1\)
are units in the quotient by the endpoint checks, \(F\) divides
\(1+X+\cdots+X^{P-1}\). For any prime \(q\mid N\), every root of
\(F\bmod q\) has order \(P\). In particular \(q\ne P\).
The roots are distinct, and their Frobenius orbits all have length
\(\operatorname{ord}_P(q)\). This length divides \(p\), the degree.
The powers of two form the entire subgroup of order \(p\) modulo
\(P\), so \(q\) has an excluded residue. Thus \(q=N\).

Conversely, at a prime \(N\) choose any nontrivial \(P\)-th root
\(w\). The polynomial
\[
                  F(X)=\prod_{i=0}^{p-1}(X-w^{2^i})
\]
has the required properties. The roots multiply to
\(w^{2^p-1}=1\) and squaring cyclically permutes them, giving (1).

### A false positive if the return check is skipped

Take \(p=13,\ P=8191\) and
\[
              N=378P^2+1=25360957819=71\cdot357196589 .
\]
Put \(u=8502776495\). The replay verifies \(u^7=1\bmod N\)
and \(\gcd(u-1,N)=1\). Use
\[
     F(X)=(1+X+\cdots+X^{10})(X-u)(X-u^2)(X-u^4).
\]
The endpoint checks and (1) pass. Over either factor the two root
cycles have lengths ten and three, from the orders of two modulo
eleven and seven. Equation (2) fails. This example is squarefree
over both fields.

## Reconstruction by doubling the precision

Write \(f=-F=U(X^2)+XV(X^2)\). Supply the coefficients of \(f\)
at \(1,3,\ldots,p-2\). Its leading coefficient \(-1\) completes
\(V\), and \(U(0)=1\). Equation (1) is equivalent to
\[
        U(X)^2=U(X^2)+X\big(V(X^2)+V(X)^2\big).                \tag{3}
\]
Given \(U\) modulo \(X^k\), add
\[
 \frac{U(X^2)+X(V(X^2)+V(X)^2)-U(X)^2}{2U(X)}
                         \pmod{X^{2k}}
\]
to determine \(U\) modulo \(X^{2k}\). The denominator is a unit.
A correction divisible by \(X^k\) leaves \(U(X^2)\) unchanged
at this precision, and its square vanishes. This gives uniqueness.
Stop at \((p+1)/2\) coefficients and check (1) in full, since
higher coefficients of (3) also impose constraints.

There is a degree limit on compressing the inverse substitution.
On any root \(x\) of \(F\bmod q\) the unique preceding root is
\(-U(x)/V(x)\). Indeed a predecessor \(y\) has
\(0=f(y)=U(x)+yV(x)\). If \(V(x)=0\), both \(y\) and \(-y\)
would be roots, impossible for an odd-order orbit. For any other
rational expression \(A/B\) recovering those predecessors with
no poles, \(F\bmod q\) divides \(A^2-XB^2\). This polynomial is
nonzero because \(X\) has odd order at zero. Consequently
\(\max(\deg A,\deg B)\ge(p-1)/2\), attained by \(U,V\).

## Coefficient height

Lift the coefficients \(f_i\) of \(f\) to least absolute residues
in \(\mathbf Z\), put \(H=\max_i|f_i|\), and write \(s\) for the
number of nonzero coefficients. Every valid certificate satisfies
\[
                  N\le\sum_i f_i^2+H\le sH^2+H .             \tag{4}
\]
Otherwise all coefficients of \(f(X)f(-X)-f(X^2)\) have absolute
value less than \(N\), by Cauchy–Schwarz applied to the convolution.
They vanish modulo \(N\), so the identity holds over the integers.

In that case every complex root has all its successive squares
among the roots. They are nonzero and the set is finite, so every
root is a root of unity. Every cyclotomic factor \(\Phi_m\) has
\(\varphi(m)\le p\). After reduction modulo a prime \(q\mid N\),
its roots have order dividing \(m\) since \(\Phi_m\mid X^m-1\).
By (2) they have order \(P\). Thus \(P\mid m\), contradicting
\(\varphi(m)\ge P-1>p\).

For the sparse labels \(N>2^{408839528}\) and \(s+1\le p+2<2^{28}\).
Since \(H\ge1\), (4) forces \(H>2^{204419750}\).

## A bound on sparse orbit polynomials

Reduce a valid certificate modulo any prime \(q\mid N\), and let
\(S\) be the support of \(f\bmod q\) with size \(s_q\). Then
\[
                         p\le 2^{s_q-2}.                       \tag{5}
\]
At the record exponent this requires at least 30 nonzero coefficients.
The following proof applies to any single squaring orbit of a
primitive \(P\)-th root over a field of odd characteristic other
than \(P\).

Form an integer matrix with columns indexed by \(S\) and rows
\(e_i+e_j-e_k-e_l\) whenever \(i+j=k+l\) is even and all four
indices are in \(S\), allowing repetitions. Its kernel contains
the constant vector and the vector of indices. We first show its
rank modulo \(q\) is at least \(s_q-2\).

For a vector \(d\) in the kernel over the field, set
\(V_d(X)=\sum_{i\in S}d_i f_i X^i\). The identity for \(f\) implies
\[
   2V_d(X^2)=V_d(X)f(-X)+f(X)V_d(-X).
\]
Indeed in each even degree all pair sums of the \(d_i\) agree,
so the convolution is multiplied by that common value. At degree
\(2i\) with \(i\in S\) the diagonal pair gives \(2d_i\).
Odd degrees cancel. On any root \(x\), differentiation of the
original identity also gives \(2x f'(x^2)=f'(x)f(-x)\).
Consequently \(V_d(x)/(x f'(x))\) is unchanged by squaring.
All roots belong to one cycle since two has order \(p\) modulo \(P\).
With \(\lambda\) the common ratio, \(V_d-\lambda Xf'\) is a
constant multiple of \(f\), by its degree and the distinct roots.
Thus \(d_i\) is affine in \(i\).

The rank over \(\mathbf Q\) is therefore exactly \(s_q-2\).
Choose that many independent rows. Deleting the columns \(0,p\)
gives a nonzero square determinant because an affine function
vanishing at both endpoints is zero. This determinant is divisible
by \(p\), since the vector of interior indices is a nonzero kernel
vector modulo \(p\). An interior index must occur because otherwise
\(f(1)=0\bmod q\).

Finally, expand every row as \((e_i-e_k)+(e_j-e_l)\).
Each of the \(2^{s_q-2}\) determinants in the expansion has
absolute value at most one. Such a matrix has at most two nonzero
entries in each row, of opposite signs when both occur. Expand a
row with at most one entry, or use the all-ones kernel vector if
every row has two. This proves (5).

## Scaled checks

The replay builds the orbit for \(N=B P^2+cP+1\) using
\(w=3^{(N-1)/P}\bmod N\). For each input it checks primality of
\(P\), the root order, reconstruction, (1), (2), (4) and (5).
It also changes the first supplied coefficient and checks rejection.
Direct powering independently checks (2) through \(p=127\) and
rejects the composite example.

| \(p\) | \(B\) | \(c\) | Input bits | Nonzero coefficients | Height bits |
|---:|---:|---:|---:|---:|---:|
| 13 | 22 | 0 | 31 | 14 | 30 |
| 13 | 7 | 3 | 29 | 14 | 28 |
| 89 | 12 | 0 | 182 | 90 | 181 |
| 127 | 180 | 0 | 262 | 128 | 261 |
| 521 | 426 | 0 | 1,051 | 522 | 1,050 |

A separate enumeration takes \(p=3,5,7,13,17\) and the first
three primes \(q=1\bmod P\) for each. Choose a generator of the
\(P\)-th roots modulo \(q\) and take the smallest exponent in each
doubling orbit. Expanding the product directly, all **25,098**
orbits in these fifteen fields had full support. The general bound
proved here is (5).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_orbit.py
~~~
