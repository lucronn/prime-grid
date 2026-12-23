# A shared certificate for the sixteen positive neighbors

The [neighborhood](grid_proth_neighborhood.md) gives 32 extra possible
prime positions \(q=Y/A+c\), where \(c=\pm3^a,\ 1\le a\le16\).
For **all sixteen positive offsets** the same two systems of equations
certify primality, one for each parity of \(a\). Each system can check
any subset of its eight candidates by the Chinese remainder theorem.

The direct certificate requires 83,048,209 elliptic isogeny steps and
about 3.45 PB of full-width coordinates for one even exponent, twice
that for an odd exponent. A batch widens the modulus. This gives an
exact proof route with substantial generation and verification costs.
The negative offsets give real quadratic fields in this construction.
The small-factor bounds below apply to both signs.

[Single-thread replay](grid_proth_companions.py) · [Proth interval](proth_binary_interval.md)

## What is known about the group orders

Let \(N=50331647\), \(A=6j+5\le N\), \(L\) the lcm of positive integers
through \(N\) coprime to six, and \(Y=2^{186964201}L^2\).
Write \(B=Y/A\). For an integer \(u>0\) let \(S(u)\) be the product
of all its prime powers at primes through \(N\), with full exponents.
Across the 268,435,456 combinations of label and extra offset,
\[
  S(q-1)=|c-1|\,3^{v_3(q-1)}\le1,853,020,317,992,004,\qquad
  S(q+1)=|c+1|\le43,046,722 .
\]
The first maximum is attained at \(A=45940673,\ c=-3^{15}\) with
\(v_3(q-1)=17\). The second is attained at \(c=3^{16}\).
These supply at most 51 and 26 bits respectively for tests based on
factoring \(q-1\) or \(q+1\). The construction also gives
\(\gcd(q^r-1,B)=\gcd(c^r-1,B)\le3^{16r}+1\) for any positive \(r\).
These bounds allow other factors discovered beyond the initial sieve.

To check the exact smooth parts, first take \(p\le N,\ p\ne3\).
The valuation of \(B\) is at least \(e=\lfloor\log_p N\rfloor\).
That of \(c\pm1\) is at most \(e\) since \(0<|c\pm1|<N\).
A further increase is possible only on equality of valuations.
At two the power in \(B\) rules this out. Factoring all \(3^a\pm1\)
leaves just four possible odd primes for equality, each with \(e=1\).

| \(p\) | \(\lvert c\pm1\rvert\) |
|---:|---:|
| 16,493 | 4,782,970 |
| 398,581 | 1,594,324 |
| 797,161 | 1,594,322 |
| 21,523,361 | 43,046,722 |

For equality we need \(p\mid A\). In that case \(p^2\mid q\pm1\)
would imply \(p^3\mid Y+A(c\pm1)\). The replay checked both signs
of each table entry for every such \(A\) and found zero occurrences.
Finally \(q\equiv1\bmod3\). To maximize \(v_3(q-1)\) for each offset,
solve \(A\equiv-Y/(c-1)\bmod3^e\). The least positive odd solution
automatically has residue 5 modulo 6. Starting at \(e=40\), the first
exponent having that solution at most \(N\) is the maximum. All 32
maxima were at most 20.

## A positive offset as a norm

Write \(A=d r^2\) with \(d\) squarefree. Then \(d\equiv5\bmod6\).
Set
\[
 D=2d\ge10,\qquad T=2^{93482100}L/(dr),\qquad q=DT^2+3^a,\qquad
 k=83048209.
\]
Here \(dr\mid L\), \(3\nmid T\), and \(2^k\mid T\). The 332,192,842-bit
size of \(Y\) and \(A\ge5\) give \(q<2^{332192840}\).
In particular \(D4^k>\sqrt q\).

For even \(a\) put \(G=D\), and for odd \(a\) put \(G=3D\).
Every prime \(p\mid q\) is above \(N\) by the neighborhood sieve and
is coprime to \(6DT\). It splits in \(K=\mathbb Q(\sqrt{-G})\).
A square root of \(-G\) modulo \(p\) is \(3^{\lceil a/2\rceil}/T\).
The squarefree even \(G\) gives maximal order
\(\mathbb Z[\sqrt{-G}]\). Denote by \(H_i\) the ring class polynomial
of \(\mathcal O_i=\mathbb Z[2^i\sqrt{-G}]\), discriminant \(-4G4^i\).

### The equations

For even \(a\) work in \(R=\mathbb Z/q\). For odd \(a\) take one
witness \(z\bmod q\) and put
\[
 s=z^3+36z^2-1916z-50976,\qquad t=(z+54)(z+246)^3,\qquad
 R=(\mathbb Z/q)[X]/(X^2-sX+t).
\]
Require \(s^2-4t\) a unit modulo \(q\) in the odd case.

Supply \(J_0,\ldots,J_k\in R\). Require
\[
 H_0(J_0)=H_1(J_1)=0,\qquad
 \Phi_2(J_{i-1},J_i)=0\ (1\le i\le k),\qquad
 J_i-J_{i-2}\in R^\times\ (2\le i\le k),
\]
where \(\Phi_2\) is the classical level-two modular polynomial.
For odd \(a\) also require \(J_k=X\). The norm of \(u+vX\) is
\(u^2+suv+tv^2\), so unit checks reduce to integer gcds.

The odd endpoint specifies a horizontal 3-isogeny. The standard
\(X_0(3)\) parameter \(u\) gives the unordered pair
\[
 j=(u+27)(u+3)^3/u,\qquad j'=(u+27)(u+243)^3/u^3.
\]
The dual replaces \(u\) by \(729/u\). Their sum and product are
exactly \(s,t\) for \(z=u+729/u\). This identity works over an
algebraic closure at every \(p\mid q\), since \(u\ne0\) and \(p>3\).

### Why the equations force primality

Reduce at \(p\mid q\) and evaluate \(X\) at each of the two roots
in \(\overline{\mathbb F}_p\) in the odd case. Ordinary
CM reduction applies since \(p\) splits and avoids the discriminant
and every conductor \(2^i\). In particular the roots of \(H_i\)
are distinct ordinary invariants of exact endomorphism order
\(\mathcal O_i\). One way to see preservation of the order is that
prime-to-\(p\) Tate modules retain their multiplier rings in good
reduction, while the order was already maximal at \(p\).
The ideal class action on these invariants is free and transitive,
with Frobenius acting by a prime over \(p\) or its inverse.
Special ordinary invariants 0 and 1728 would require
\(K=\mathbb Q(\sqrt{-3})\) or \(\mathbb Q(\sqrt{-1})\), both excluded.

The first two invariants have levels zero and one. At every level
\(i\ge1\), exactly one 2-isogeny ascends to level \(i-1\), the dual
of the preceding step. The other two descend. The unit condition
excludes the ascending neighbor in every component, so \(J_k\)
has order \(\mathcal O_k\).

For even \(a\) the endpoint is rational over \(\mathbb F_p\).
Its Frobenius class is trivial, hence
\(p=x^2+D4^k y^2\). For odd \(a\) Frobenius preserves the unordered
pair of endpoints. Both have the same endomorphism order, so the
3-isogeny is horizontal. Since 3 ramifies and avoids the conductor,
the unique horizontal edge is given by
\(\mathfrak t=(3,2^k\sqrt{-3D})\). Its square is \((3)\), and it is
nonprincipal since the principal norm form cannot represent 3.
Frobenius thus acts either trivially or by this class. In the former
case \(p=x^2+3D4^k y^2\). In the latter, multiplying the prime ideal
by \(\mathfrak t\) gives a principal ideal of norm \(3p\), hence
\(p=3x^2+D4^k y^2\). In each form \(y\ne0\), so \(p>D4^k>\sqrt q\).
This holds for every prime divisor and proves primality.

Conversely, if \(q\) is prime, the given expression for \(q\) is
the principal form for even \(a\), or \(3x^2+D4^k y^2\) for odd
\(a\), with \(x=3^{\lfloor a/2\rfloor}\), \(y=T/2^k\).
For even \(a\) every endpoint is rational. For odd \(a\) Frobenius
swaps the endpoints of each unique horizontal 3-edge, making
\(z\) rational and the discriminant nonzero. Taking the unique
ascending path from an endpoint supplies all earlier nodes over
the same field.

## Sharing the equations and checking examples

For a fixed label and parity, the starting polynomials, edge rules
and depth are identical for all eight offsets. Distinct candidates
are coprime because their difference has absolute value below \(N\).
Thus the same equations modulo any subset product check the conjunction
of the individual claims. The bound on \(p\) is applied to each
individual candidate. Independent witnesses combine coordinate by
coordinate by CRT. All eight together require approximately eight
times the bit width.

The replay tested \(D=10,58\), depths 2 through 4 and
\(T=2^k b\) with \(b=1,5,7,11\), retaining
\(q<(D4^k)^2\). The 197 cases covered all 16 exponents.
It built paths from the exact endpoint class polynomial for the
62 primes and verified them with the first two class polynomials
and edge equations. For the 135 composites it found a prime factor
with no admissible endpoint. For odd exponents this check eliminated
\(X\) by reducing \(H_k\) modulo \(X^2-sX+t\), then finding common
roots in \(z\) of the two remainder coefficients.

| Exponent parity | Primes accepted | Composites excluded | Two-prime CRT certificates checked |
|---|---:|---:|---:|
| Even | 32 | 63 | 8 |
| Odd | 30 | 72 | 8 |

One common base \(58\cdot16^2\) gave the odd pair 14,851 and 15,091
and the even pair 14,929 and 73,897. The full small-factor calculation
and all scaled checks took 1.36 seconds elapsed with 269,434,880 bytes
peak resident memory. Prize-size CM witness generation remains open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_companions.py
~~~
