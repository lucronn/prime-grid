# A prime with the same subgroup character table

The composite \(M=2047=23\cdot89\) and the prime \(Q=2337311131\)
give the same [predicted phases](principal_phase_table.md) and quadratic
signs for every shift \(x^d-1\), \(1\le d\le10\), of a subgroup of order 11. The
distinguished generator is 2 modulo \(M\) and \(2062737169\) modulo
\(Q\). The latter value matters. The actual integer 2 has order
different from 11 modulo \(Q\).

More generally, every such table, including a class of refinements with
different power denominators, occurs over infinitely many prime fields.
This rules out a proposed screen using polynomial identities valid on
an arbitrary distinguished subgroup. The argument extends the
[abelian character product](../../cofactor/reuse/transfer/characters.md)
and the [oriented Frobenius construction](principal_orientation.md).

## Inputs and predictions

Fix a prime \(p\ge5\), let \(M=2^p-1\), \(K=\mathbf Q(\zeta)\) with
\(\zeta=\zeta_p\), and set \(\lambda=2-\zeta\). Evaluation at 2 gives
\[
 \mathcal O_K/(\lambda)
 =\mathbf Z[X]/(\Phi_p(X),2-X)
 \simeq\mathbf Z/M=:R .
\]
In particular
\[
 (\lambda)=\prod_{q^v\parallel M}\mathfrak q^{\,v},
 \qquad \mathfrak q=(q,\zeta-2),\qquad N\mathfrak q=q .
\]
Indeed each \(q\mid M\) gives a single maximal ideal of this quotient
over \(q\), of residue degree one. Comparing the ideal norm with \(M\)
gives the exact valuation \(v\). No squarefreeness assumption is needed.

Take any finite set \(S\subset K^\times\) of units at every
\(\mathfrak q\mid(\lambda)\), for example all \(\zeta^d-1\) with
\(1\le d<p\). Let \(a_2\in R^\times\) denote evaluation of \(a\in S\)
at \(\zeta=2\). Define the signed prediction and phase by
\[
 \begin{aligned}
  \chi(a)&=(a_2/M)\,\zeta^{E(a)/2\bmod p},\\
  E(a)&=\sum_{q^v\parallel M}v e_q(a)\bmod p,\qquad
  2^{e_q(a)}=a_2^{(q-1)/p}\bmod q .
 \end{aligned}
\]
Here \((a_2/M)\) denotes the Jacobi symbol. For prime \(M\), \(\chi(a)\)
reduces to \(a_2^{(M-1)/(2p)}\), by comparing the square and the \(p\)-th
power. The [individual-factor calculation](principal_eisenstein.md)
explains how the same character operates on composites.

Allow a common multiple \(D\) of \(2p\) dividing \(M-1\), and any
congruence modulus \(B\ge1\) prime to \(M\). Put
\[
  L=K(\mu_D,\mu_B,\{a^{1/D}:a\in S\}).
\]
It is finite Galois over \(K\) and unramified at the indicated
\(\mathfrak q\). At these places the root-of-unity orders are units,
and each radical polynomial \(T^D-a\) has unit discriminant.

For each \(\mathfrak q\) choose a prime above it in \(L\), with
arithmetic Frobenius \(f_q\). In a fixed order take
\[
 g=\prod_{q^v\parallel M}f_q^{\,v}.
\]
On both groups of roots of unity \(g\) acts by raising to \(M\).
In particular it fixes \(\mu_D\). For each \(m\mid D,\ a\in S\), define
\[
  b_m(a)=g(a^{1/m})/a^{1/m}\in\mu_m .
\]
These labels are independent of the choice of the radical, and
\(b_m(a)=b_D(a)^{D/m}\). For \(m\mid2p\) every \(f_q\) already fixes
\(\mu_m\). Its ratio reduces at the chosen prime to \(a_2^{(q-1)/m}\)
by Frobenius. Reduction is injective on \(\mu_m\), since \(q\nmid m\).
The ratios therefore multiply with the stated multiplicities, giving
\[
 b_p(a)=\zeta^{E(a)},\qquad b_2(a)=(a_2/M),\qquad b_{2p}(a)=\chi(a).
\]
For larger denominators the order of the product and the choices of
primes above the factors may matter. We allow **every** such choice,
with one common \(g\) for all inputs. This specifies the scope of the
mixed predictions. The construction is an existence argument involving
the factors, with no assumption of a fast formula for the extra labels.

## Realization at genuine primes

By the Chebotarev density theorem the conjugacy class of \(g\) occurs
at a positive density of prime ideals of \(K\). Prime ideals of norm
at most \(X\) and residue degree greater than one account for only
\(O_K(\sqrt X)\), since the rational prime below one is at most
\(\sqrt X\). Thus infinitely many degree-one prime ideals realize the
class. Choose an extension of each prime to \(L\) so its Frobenius is
exactly \(g\). Discard the finitely many bad primes for denominators,
zeros of inputs, ramification and root orders.

Write \(Q\) for the rational prime below one such ideal, and write
\(x\) for the image of \(\zeta\) in \(\mathbf F_Q\). Then \(x\)
has order \(p\), \(Q\equiv M\bmod B\), and \(Q\equiv1\bmod D\).
The image of every \(D\)-th root of unity lies in \(\mathbf F_Q\).
Simultaneously for all \(m\mid D\) and \(a\in S\) we obtain
\[
                  \overline{b_m(a)}
                 = \bar a^{(Q-1)/m}\quad\text{in }\mathbf F_Q .
\]
Indeed \(g\) acts by the \(Q\)-th power on residues, so division by
the radical gives the equation. Here \(\bar a\) evaluates the original
expression in \(K\) at \(\zeta=x\). The rational base \(2^d-1\) and
the algebraic base \(\zeta^d-1\) can *both* be included in \(S\).
Their \(2p\)-labels agree on the composite and therefore at the
realizing primes. Equality of those labels places no requirement on
the underlying field values to coincide.

## Which tests transfer

Suppose a fixed polynomial equality holds at **every** prime field
as above for every compatible choice of a primitive \(D\)-th root
and its distinguished \(p\)-th root. It may also be conditioned on
the congruences and the observed labels represented as discrete
exponents of these roots. Allow inputs from \(S\), the roots, the
predicted values and fixed rational coefficients with denominators
coprime to \(M\). A rational expression also works when the inverted
quantities are units at every prime above \((\lambda)\). Finite
sums, products, shifts on the subgroup and comparisons of different
power denominators are covered. For \(D=2p\), finitely many further
character queries on such unit expressions built from earlier outputs
can be included in \(S\) along any branch selected by the labels.

Choose \(\eta=\zeta_D\) with \(\eta^{D/p}=\zeta\), and interpret all
labels as powers of \(\eta\). After the labels are fixed, the difference
of the two sides is an element of \(K_D=\mathbf Q(\eta)\). At infinitely
many distinct rational primes its reduction vanishes by the preceding
construction. A nonzero algebraic number has only finitely many prime
divisors, so the difference is zero in \(K_D\) itself.

Consequently the equality holds after reduction in
\[
                 R_D=\mathcal O_{K_D}/\lambda\mathcal O_{K_D}
\]
including the **full** prime-power precision at every factor of \(M\).
Elements integral locally at the primes above \(\lambda\) reduce using
denominators that are units there. The natural map \(R\to R_D\) is
injective. Indeed, if \(a\in\mathcal O_K\) lies in
\(\lambda\mathcal O_{K_D}\), then \(a/\lambda\in K\) is integral,
so \(a/\lambda\in\mathcal O_K\). For \(D=2p\) this is simply \(R\).
For general \(D\) the extra roots can require an extension ring. An
equality descends to \(R\) if its two sides lie there, or under any
compatible specialization \(R_D\to R\) when one exists. This argument
does not assert that such a specialization always exists.

The proof covers universal equalities. Nonvanishing and inequalities
need separate arguments, since a nonzero algebraic number can vanish
at a divisor of \(M\). It also leaves open tests exploiting **the
actual field equation \(x=2\)**, the exact size or digit expansion of
\(Q\), or a modular power computed independently of the predicted
labels. A prime required to satisfy \(x=2\) would divide \(2^p-1\),
so the infinite family above could not satisfy that extra demand.

## Explicit match and mixed denominators

For \(p=11,\ M=2047,\ Q=2337311131,\ x=2062737169\), use \(D=66\)
and \(B=1452\). We have \(Q\equiv M\bmod B\). With
\(z=2026765306\bmod Q\), the order of \(z\) is 66 and \(z^6=x\).
The entries \(k_d\) defined by \((x^d-1)^{(Q-1)/66}=z^{k_d}\)
for \(1\le d\le10\) are
\[
       (22,55,10,58,27,54,7,13,46,1).
\]
Their cubed values \(z^{3k_d}\) reproduce all ten signed predictions
\(\chi(\zeta^d-1)\) evaluated at \(\zeta=x\).

These particular 66th-power labels can occur for the product \(g\)
above. To see this, first omit \(\mu_B\) and let \(S\) consist of
the ten inputs. Set \(V=\operatorname{Gal}(L/K(\mu_3,\{a^{1/22}\}))\).
This is an elementary abelian 3-group by the ratios on the cube
roots of the \(a\), since these and their 22nd roots generate the
66th roots. Both \(23\) and \(89\) are \(2\bmod3\). Hence \(f_{23}\)
and \(f_{89}\) act on \(V\) by inversion under conjugation, as seen
on those ratios in \(\mu_3\). Take the Frobenius \(f_Q\) with
\(\eta\mapsto z\) under reduction at the chosen prime. Its action
on \(\mu_3\) and all 22nd roots agrees with \(f_{23}f_{89}\) by
the checked table. Thus \(f_Q(f_{23}f_{89})^{-1}\in V\). Conjugating
\(f_{23}\) by \(t\in V\) replaces it by \(t^2f_{23}\), and the
squaring map on \(V\) is onto. This realizes the desired product by
choice of the prime above 23. On adjoining \(\mu_B\), any lifts of
these primes preserve the match since \(Q\equiv M\bmod B\).
Neither \(\mathbf F_{23}\) nor \(\mathbf F_{89}\) contains a primitive
cube root of unity, illustrating why the refinement uses \(R_D\).

The following standard-library replay verifies the primality of \(Q\)
by trial division and computes the composite labels directly from
the two factors. It ran with Python 3.12 and assertions enabled.

~~~python
from math import isqrt

p, M, Q, x = 11, 2047, 2337311131, 2062737169
assert all(Q % j for j in range(2, isqrt(Q)+1))
assert M == 23*89 and (Q-M) % (66*22) == 0
assert x != 1 and pow(x,p,Q) == 1 and pow(2,p,Q) != 1
v = next(y for a in range(2,100) if (y:=pow(a,(Q-1)//3,Q)) != 1)
z = -x*x*v % Q
assert pow(z,6,Q) == x and pow(z,22,Q) == v and pow(z,33,Q) == Q-1
logs = {pow(z,j,Q):j for j in range(66)}
assert len(logs) == 66
assert z == 2026765306
table = []
for d in range(1,p):
    a = 2**d-1
    b = pow(x,d,Q)-1
    k = logs[pow(b,(Q-1)//66,Q)]
    table.append(k)
    e = 0
    sign = 1
    for q in (23,89):
        e += next(j for j in range(p)
                  if pow(2,j,q) == pow(a,(q-1)//p,q))
        if pow(a,(q-1)//2,q) == q-1:
            sign = -sign
    predicted = sign * pow(x,(6*e)%p,Q) % Q
    assert predicted == pow(b,(Q-1)//22,Q) == pow(z,3*k,Q)
    assert pow(x,e,Q) == pow(b,(Q-1)//p,Q)
assert table == [22,55,10,58,27,54,7,13,46,1]
print(v,z,table)
~~~
