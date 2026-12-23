# An eighth-root certificate using Eisenstein descent

For the [screened grid](grid_parallel_pelldiskmiddenserectsign.md), put
\(H=B^{D/4}\), \(X=H^4\), \(N=H^8-H^4+1\). A single supplied
elliptic x-coordinate can certify primality with a main scalar of
at most **42,238,260 bits**. The certificate uses full H-torsion.
The [multiplicative certificate](grid_parallel_pelldiskmiddenserectsignspecial.md)
uses an order near the fourth root. An elliptic step costs several
modular products, so scalar length alone does not establish a speedup.

The projection that generates the new coordinate still has a long
scalar. A general counting argument below shows why shortening that
projection while keeping a reasonable success probability is hard.
The [replay](grid_parallel_pelldiskmiddenserectsigneighth.py) checks the
descent, certifies 55 reduced primes and tests the counting bound on
every x-coordinate over a field of 1,678,321 elements.

## A split in the Eisenstein integers

Write \(\omega^2+\omega+1=0\), \(\mathcal O=\mathbf Z[\omega]\).
For positive integral H define \(G=\omega H\), \(a=v_2(H)\). Assume
\[
                     2^a>16\sqrt H .
\]
Then \(\pi=1+\omega H^4=1+G^4\) has **no proper nonunit divisor
congruent to one modulo H** in \(\mathcal O\). Its norm is N.
On the grid \(a\ge28203552\) and
\(41530365<\log_2 H<42238260\). These bounds follow by interval
arithmetic at the endpoints. In particular the hypothesis holds.

If such a divisor existed, its complement would also be one modulo G.
Write
\[
  1+G^4=(1+Gu)(1+Gv),\qquad u+v=tG,\qquad uv=G^2-t.
\]
Here u and v are nonzero, and
\[
                 u^2+G^2=t(uG+1).
\]
Consequently t is a square modulo four, since \(4\mid G\).
The only possible classes are \(0,1,\omega,\omega^2\).

### Descent over a complex ring

For adjacent terms x and y in the recurrence with next term \(ty-x\),
the equation \(x^2+y^2=t(xy+1)\) is invariant. Start at u and G.
Suppose the two-sided sequence never reaches zero. Minimize
\(|x|\), then the absolute value of its smaller neighbor y. We have
\[
                   |tx-y|\ge |y|\ge |x|\ge1.
\]
Write \(R=|y/x|\), \(T=|t|\). Since \(y(tx-y)=x^2-t\),
\(|y|^2-|x|^2\le T\). If \(|x|\ge3\), then
\[
 R^2-1\le T/9,\qquad T\le(9/8)(R+1/R).
\]
This gives \(R<6/5,\ T<12/5\). For \(z=y/x\),
\(t=z+1/z-t/(x^2z)\). Thus
\[
 |\operatorname{Im}t|\le R-1/R+T/9\le 2T/9<\sqrt3/2 .
\]
So t is a rational integer. The square classes modulo four leave
only 0 and 1. At zero we would need a square root of minus one
in the Eisenstein field. At one, \(x^2-xy+y^2=1\) factors as
\((x+\omega y)(x+\omega^2y)=1\). Both factors are units, forcing
\(\sqrt3|y|\le2\).

In the remaining case \(|x|<3\), its norm is at most seven.
If \(Y=|y|\ge4\), then \(Y^2-7\le(7+Y^2)/(Y-1)\), impossible.
The replay enumerates all pairs with \(0<|x|<3\) and
\(|x|\le|y|<4\) by exact integer pairs. The denominator \(xy+1\)
cannot vanish, as that would also give \(x^2+y^2=0\). Requiring
integral \(t=(x^2+y^2)/(xy+1)\), a square class modulo four and
\(|tx-y|\ge|y|\) leaves just four triples. They are
\((x,y,t)=(1,\omega,\omega^2),(1,\omega^2,\omega)\) and the
simultaneous negatives of x and y. Each has \(ty-x=0\).

Thus the orbit contains zero. Its next term \(\lambda\) satisfies
\(t=\lambda^2\). Reversing direction or changing both signs if needed,
\[
 G=\lambda U_j(t),\qquad
 U_0=0,\quad U_1=1,\quad U_{i+1}=tU_i-U_{i-1}.
\]
The two neighbors of G are u and v, so \(j\ge2\). At \(j=2\)
we would have \(G=\lambda^3\), which is impossible since
\(G/\bar G=\omega^2\) and the field contains no primitive ninth root.

### Bounding the power of two

Two is inert in \(\mathcal O\). For \(z\ne0\), \(2^{v_2(z)}\le|z|\).
Put \(m=|\lambda|\) and \(V_i=2U_{i+1}-tU_i\).
The recurrence identities
\[
 U_{rk}(t)=U_r(t)U_k(V_r(t)),\qquad
 V_{2i}=V_i^2-2,\qquad V_{2i+1}=V_iV_{i+1}-t
\]
follow by substituting \(t=z+1/z\). If \(c=2\bmod4\) then
\(V_i(c)=2\bmod4\) for all i by its linear recurrence. Hence
\(v_2(U_k(c))=v_2(k)\) by doubling from odd indices.

If \(\lambda\) is even, j must be even, say \(j=2k,\ k\ge2\).
Here \(U_2=t\) and \(V_2=t^2-2=2\bmod4\), so
\[
              a=3v_2(\lambda)+v_2(k),\qquad 2^a\le km^3.
\]
For odd \(\lambda\), the first even U has index r equal to three
or five, and \(V_r=2\bmod4\). The twelve odd classes of \(\lambda\)
modulo four give four and eight cases respectively. Reduction
modulo two is a reversible recurrence. Starting again from a zero
and a nonzero neighbor scales the original sequence, hence \(j=rk\).
We obtain \(a=v_2(U_r)+v_2(k)\). The factorizations
\[
 U_3=(t-1)(t+1),\qquad U_5=(t^2-t-1)(t^2+t-1)
\]
have both factors even when their index is r. Their difference has
valuation one, so one factor contributes just one power of two.
The triangle inequality gives \(2^a\le6km^{r-1}\).

For \(m\ge\sqrt3\), induction using the reverse triangle inequality gives
\(H\ge m(m^2-1)^{j-1}\). In the even case divide this lower bound by
\((km^3/16)^2\). At \(k=2\) the ratio is
\(64m(1-1/m^2)^3>1\), and it increases since \(m\ge2\).
In the odd case divide by \((6km^{r-1}/16)^2\). At \(k=1\)
the ratio is \((64/9)m(1-1/m^2)^{r-1}>1\). Each increment in k
multiplies it by at least \(2^r/4\). Both contradict the hypothesis.

For \(m=1\), the real case \(t=1\) has bounded periodic U.
Otherwise t is \(\omega\) or \(\omega^2\), r is five, and
\(|U_5|=4\), giving \(2^a\le4k\). Choose the larger root in modulus
of \(z+1/z=t\). It has modulus above \(3/2\) because
\(|\operatorname{Im}t|=\sqrt3/2>3/2-2/3\).
Also \(|z-1/z|=|t^2-4|^{1/2}<3\).
Thus \(H=|U_{5k}|>((3/2)^{5k}-1)/3\ge k^2\), again a contradiction.

## A certificate using one coordinate

Supply t modulo N, require \(\gcd(t^3+1,N)=1\), and take
\[
      E_d:\ d y^2=x^3+1,\quad d=t^3+1,\quad P=(t,1).
\]
The symbol t here is the supplied coordinate. Use the
[projective formulas](grid_parallel_pelldiskmiddenserectsignbatch.md)
for scalar multiplication. In the residue ring put \(\omega=X-1\)
acting on x by multiplication. Check the following at every prime
divisor of N by testing zero modulo N for equalities and invertibility
for inequalities.

1. \([H]P\) is infinity, and \(Q_r=[H/r]P\) is finite at every
   prime r dividing H.
2. For each root c of \(c^2+c+1=0\bmod r\), require
   \(x([c]Q_r)\ne\omega x(Q_r)\).

For \(r=3\) the only c is one. For \(r=2\bmod3\) there are none.
The second check ensures that \(Q_r,\omega Q_r\) are independent
in \(E[r]\). Conversely, equal x-coordinates would mean equal or
opposite points, either of which would violate independence.
Consequently P and \(\omega P\) are a basis of \(E[H]\) by reduction
at each r. The replay shares the initial multiplication by
\(H/\operatorname{rad}(H)\), then uses scalars of at most 60 bits
because \(\operatorname{rad}(H)\le2\cdot61487\cdot21523\cdot sq\).
The grid already gives the factorization of H using the small inputs.

For sufficiency take any prime \(p\mid N\). It exceeds three and
splits in the Eisenstein ring. The ideal above p obtained by evaluating
\(\omega\mapsto X-1\bmod p\) divides \((\pi)\).
The ring is Euclidean. A generator has norm p, so its endomorphism
has degree p and zero differential. It is Frobenius up to a unit,
by factoring this purely inseparable map through Frobenius.
Choose the associate \(\alpha\) equal to Frobenius on the twist.
It fixes P. Writing \(\alpha=a+b\omega\) and using independence
gives \(a=1,\ b=0\bmod H\). Thus \(\alpha\) is a divisor of
\(\pi\) congruent to one modulo H. The descent forces \(p=N\).

For necessity, at prime N the Frobenius of the untwisted curve is
\(\pi\) or \(-\pi\), as both Frobenius and \(\pi\) fix the rational
two-torsion. The point \((0,1)\) of order three fixes the sign, positive
exactly for \(3\mid H\). Choose the quadratic twist with Frobenius
\(\pi\). The rational points form \(\ker(\pi-1)=E[X]\).
There is a basis of \(E[H]\) of the form \(P,\omega P\).
Indeed for each r the action is nonscalar on \(E[r]\).
Otherwise \(\omega-c\) would kill \(E[r]\) for an integer c,
so \((\omega-c)/r\) would be an integral endomorphism, impossible
in the maximal order \(\mathcal O\). Choose a vector outside the
eigenlines at each r, lift and combine by the Chinese remainder
theorem. Rescaling y to one gives the required coordinate since
\(H>2\). Projecting from \(E[X]\) by \([H^3]\) reaches all such P.

## How much can the projection be shortened?

At a prime the [four column seeds](grid_parallel_pelldiskmiddenserectsignbatch.md)
have \([X/2]P\) of order two. A scalar sending any one of those
points to order H must contain exactly \(3v_2(H)\) powers of two,
at least **84,610,656**. This applies even to one successful seed.

A broader restriction applies to a nonconstant rational map of a
uniform field x-coordinate. The x-coordinates of valid witnesses
lie among the at most \(H^2\) coordinates of \(E[H]\) over the
algebraic closure. All twists use the same x-coordinate there.
A rational map of degree d has at most d preimages of each target.
Hence even a success probability of \(2^{-64}\) requires
\[
      d\ge\frac{N}{2^{64}H^2}>\frac{H^6}{2^{65}} .
\]
The same inequality holds for the sum of degrees of multiple
nonconstant maps tried on that input. Even \(2^{64}\) branches
require a branch of degree above \(2^{249182061}\).
For a single map, a projective polynomial circuit starting with
constants and x, with arbitrary linear operations and binary products,
therefore needs at least **249,182,126** product layers. A product
can at most double the degree. A direct formula for one special
constant coordinate or a method tailored to sparse inputs would
need different analysis.

At \(H=6,\ N=1678321\), below the descent hypothesis, N is
independently prime. There are nine valid generator coordinates.
On two-torsion all three nonzero points work, and on three-torsion
six of nine points lie outside the single eigenline. Pairing signs
gives nine. The replay enumerates all field inputs with a separate
formula for tripling. The degree bound is attained for every target.

| Scalar | Degree | Inputs that reach any of the nine |
|---:|---:|---:|
| 1 | 1 | 9 |
| 6 | 36 | 324 |
| 36 | 1,296 | 11,664 |
| 216 | 46,656 | 419,904 |

## Independent checks

Of 907 eligible \(H=2^a c\) with \(6\le a\le27\), odd
\(1\le c<130\), FLINT found 55 primes. All received certificates
in 136 seed projections. An independent affine group law enumerated
the lines at every r to check independence. Doubling the certificate
failed on all 55 primes. Trying seed two on the 852 composites gave
564 finite projections with invertible denominator, all rejected.
The rest failed at projection. The first positive case has
\(H=6144\), \(N=2030531149437843570936218910721\), seed eight and
coordinate \(2000251193352068408081166999230\).

For \(H=(7\cdot2^{15})^{32}\) the 4,559-bit control passed with
seed four. Base eleven gave a separate Pocklington proof.
The prize-size calculations here use size bounds. No prize-size
certificate has been generated.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsigneighth.py
~~~
