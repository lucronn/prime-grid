# Two Witt vectors for the joint residue classes

The [common block across all weights](proth_diffusion_gap.md) gives
26 requested coefficients on 14 residue pairs at \(Q=2^{166096401}\).
Dividing any one of those joint residue series by the whole block
gives degree **\(Q^2=2^{332192802}\)** over the field specified
below. Every nonempty XOR of the 14 normalized series has that
same degree.

There is a lower-degree route to the individual coefficients.
Recording just the \(Y\) exponent with up to four more binary
digits reduces the largest degree to **\(16Q=2^{166096405}\)**.
The final diagonal calculation recovers all factors with \(v\ge2\)
in a polynomial correction. Evaluating this correction at prize
size remains open. A second route using \(z\) alone factors the
block through one vector of \(Y\)-only scalars. [Replay](proth_diffusion_joint_witt.py)

## Which coefficients are needed?

Use the [Artin–Hasse exponential](proth_diffusion_ghost.md)
\(\mathcal E\) and the odd limit \(L(v)\) of the gap calculation.
Over the binary field put
\[
 \kappa_v=L(1)\omega_v=-L(1)8^{w(v)-1}L(v),\qquad
 D(z,Y)=\prod_{v\ge1}\mathcal E(zY^v)^{\kappa_v},
\]
where \(w(v)\) counts set bits. The exponents are 2-adic integers.
The three requested sums use the coefficients
\[
 [z^rY^s]D,\qquad r=\ell Q-3,\quad s=uQ/2-\ell,\qquad
 u\in\{5,21,29\},\quad 1\le\ell\le\lfloor u/2\rfloor .
\]
These sums are one contribution to the inverse theta calculation.

For a power of two \(q=2^b,\ b\ge1\) let \(D_{ij}\) retain exponents
\(r\equiv i,\ s\equiv j\bmod q\), keeping both original powers.
Write \(N_{ij}=D_{ij}/D\). At \(q=Q\) the requested classes are
\((i,j)=(Q-3,Q/2-\ell)\) for \(1\le\ell\le14\). The matrix in
the gap calculation uses \((j-i,j)\), an invertible relabeling
of the pairs.

All field degrees here are over
\[
             K=k(z),\qquad k=\overline{\mathbf F_2((Y))}.
\]
This grants every \(Y\)-only coefficient series as a scalar.
It permits bounds on the algebraic dependence on \(z\) even
with all those scalars available. Computing the scalars and
extracting their \(Y\) coefficients are additional operations.

## The two aggregates

Set \(R=1+p,\ S=1+w\), working modulo \(p^q,w^q\). Then
\(R^q=S^q=1\) and the products \(R^iS^j\) with \(0\le i,j<q\)
form a basis. The joint Hasse expansion is
\[
 \mathcal H(p,w)=\frac{D(zR,YS)}{D(z,Y)}=\sum_{i,j}N_{ij}R^iS^j .
\]
Also put
\[
 D_{\rm wt}(z,Y)=\prod_{v\ge1}\mathcal E(zY^v)^{v\kappa_v},\qquad
 U(p)=\frac{D(zR,Y)}{D(z,Y)},\quad
 V(w)=\frac{D_{\rm wt}(zS,Y)}{D_{\rm wt}(z,Y)} .
\]
We use the factorization
\[
                       \mathcal H=U(p)V(w)C(p,w).             \tag{1}
\]
The correction \(C\) has coefficients polynomial in \(z\) over
\(k\), as proved below.

Use length-\(b\) 2-typical Witt vectors, with Teichmüller
representatives \([a]\) and coordinatewise Frobenius \(F\).
Form two constant vectors and two vectors depending on \(z\),
\[
 A=\sum_{v\ge1}\kappa_v[Y^v],\qquad
 B=\sum_{v\ge1}v\kappa_v[Y^v],\qquad
 (1-F)X=[z]A,\qquad (1-F)Z=[z]B .                            \tag{2}
\]
The sums converge coordinatewise in \(Y\). Select the solutions
with zero constant at \(z=0\) by summing the successive Frobenius
powers of the respective right sides. The first coordinates
are \(A_0=\sum_{a\ge0}Y^{2^a}\) and \(B_0=Y\), since \(\kappa_v\)
is odd exactly on powers of two.

The coefficients of \(U,V\) belong to \(K(X),K(Z)\) respectively,
where adjoining a vector means adjoining its coordinates. To
see this use the [lifted logarithmic coefficients](proth_diffusion_template.md).
For the integral lift of \(U\), replace the arguments \(z,Y\)
by their Teichmüller representatives. With
\(a_j=\binom{2^j-1}{n-1}\), the coefficient of \(p^n\) in the
logarithmic derivative \(pU'/U\) is
\[
        a_0 X+\sum_{j\ge1}(a_j-a_{j-1})F^j X.                \tag{3}
\]
Indeed before telescoping it is
\(\sum_{j\ge0}a_j F^j([z]A)\). This formula is read modulo
\(2^{1+\nu_2(n)}\), where \(a_j\) eventually equals
\((-1)^{n-1}\). For \(1\le n<q\) the given Witt length suffices.
The same calculation uses \(Z\) for \(V\).

For clarity, a unit series in \(p\) factors successively as
\(\prod_{n\ge1}\mathcal E(c_n p^n)\). For \(n=2^a d\) with
\(d\) odd, its logarithmic coefficient divided by \(d\) is
\(\sum_{j=0}^a2^j c_{2^jd}^{2^{a-j}}\). This recovers the
binary \(c_n\) in order, since the earlier terms need just
their residues modulo two. The divisions by powers of two
may be made over the perfect closure as in the cited calculation.
The resulting coefficients lie in \(k((z))\), so any purely
inseparable roots over the separable fields \(K(X),K(Z)\)
are already in those fields. Indeed the kernel of \(d/dz\)
in either field is its square subfield since \(k\) is perfect
and \(z\) is separating.

### The correction in (1) has sharp degree

For \(a\ge0\) write
\(\mu(a)=\sum_{i:\ {\rm bit}_i(a)=1}4^i\).
Then
\[
 \deg_z [p^a w^d] C\ \le\ \frac{\mu(a)+\mu(d)}{2}.
\]
At every \(a=d\) the leading term is \((zY)^{\mu(a)}\).
In particular the largest degree in the correction is
\((q^2-1)/3\).

To prove the bound, lift (1) with the same products in characteristic
zero, now using ordinary formal variables \(z,Y\) and 2-adic
coefficients. In the truncated \(p,w\) ring put \(P_j=R^{2^j}\),
\(S_j=S^{2^j}\). The logarithm of the lifted correction is
\[
 \sum_{j\ge0,\ v\ge1}\frac{\kappa_v(zY^v)^{2^j}}{2^j}
 \left((P_j-1)(S_j^v-1)
          +\sum_{l=2}^v\binom vl(S_j-1)^l\right).             \tag{4}
\]
We may discard any individual summands of the expanded logarithm
with coefficient in \(2\mathbf Z_2\). Their sum \(W\) has zero
constant in \(p,w\) and \(\exp(-W)\) is one modulo two, since
\(n-\nu_2(n!)\ge1\) for \(n\ge1\). Thus exponentiating the retained
logarithm gives the same binary correction.

For a mixed monomial with positive \(p,w\) exponents \(m,n\),
the binomial factors in the first term of (4) have valuations
at least \(j-\nu_2(m)\) and \(j-\nu_2(n)\). A retained term
must satisfy \(j\le\nu_2(m)+\nu_2(n)\). In the second term,
take the positive exponents \(m,n\) from the first two copies
of \(S_j-1\). The identical bound holds, now using only \(w\)
degrees. In either case put \(a_1=2^{\nu_2(m)},\
a_2=2^{\nu_2(n)}\). The \(z\)-degree contributed is at most
\(a_1a_2\le(a_1^2+a_2^2)/2\).

In a product of retained terms contributing to \(p^a w^d\), the
powers of two so assigned to each variable sum to at most its
exponent. The sum of squares of those powers is at most
\(\mu(a)\) or \(\mu(d)\) respectively. Indeed complete any
unused amount by ones, then carry repeated powers of two,
which strictly increases the sum of squares. This proves the
bound even before the final reduction of the exponential.

Equality requires no unused amount or carry, and the two powers
in every term must be equal. This excludes the part involving
two copies from the same variable. Therefore for \(a=d\) there
is a unique set of possible leading terms, one for each set
bit \(i\) of \(a\), with \(m=n=2^i,\ j=2i\).
The binomial valuations there are \(i\) and \(i+\nu_2(v)\),
respectively, by factoring out the upper index divided by
\(2^i\) and applying Lucas to the remaining binomial. With
\(\nu_2(\kappa_v)=3(w(v)-1)\), only \(v=1\) survives. Its
coefficient is odd. All the chosen terms are distinct, so the
permutation count cancels the factorial in the exponential.
This gives the stated leading term, including one at \(a=d=0\).

## Exact joint degree, including the fourteen target classes

The Galois group of \(K(X,Z)/K\) is
\((\mathbb Z/q)^2\), acting by \(X\mapsto X+a,\ Z\mapsto Z+d\).
Indeed a solution of (2) differs from any other by two Witt
constants in \(W_b(\mathbf F_2)=\mathbb Z/q\). The two first
coordinates give independent quadratic extensions since each
nonzero binary combination of \(z A_0,z B_0\) has a simple
pole at infinity. Such a pole is impossible for \(f^2+f\)
over \(K\). The translation subgroup thus maps onto both bits
jointly modulo two, so it is all of \((\mathbb Z/q)^2\) by
lifting two generators with odd determinant.

By (3) the translation by \(a\) adds \(a(-1)^{n-1}\) at the
needed precision. This is exactly the logarithmic coefficient
of \(R^a\), so \(U\) is multiplied by \(R^a\). Similarly \(V\)
is multiplied by \(S^d\). Since \(C\) lies over the base,
translation permutes the \(N_{ij}\) by all cyclic shifts in the
two coordinates. Their sum is one by evaluating (1) at
\(p=w=0\).

In fact these \(q^2\) series are a normal basis over \(K\).
For the two unit translations \(T_1,T_2\) put \(M_i=1+T_i\).
Then \(M_i^q=0\) and
\(M_1^{q-1}M_2^{q-1}N_{00}=\sum_{ij}N_{ij}=1\).
The \(q^2\) vectors \(M_1^a M_2^d N_{00}\) for
\(0\le a,d<q\) are independent. In a relation choose the least
\(a\) present and then the least \(d\) at that \(a\), and
apply \(M_1^{q-1-a}M_2^{q-1-d}\) to isolate its coefficient.
These vectors lie in the span of the translates, proving the claim.

A sum of distinct normalized classes therefore has exactly the
translation stabilizer of its index set. At \(q=Q\) every nonempty
subset of the fourteen target pairs has trivial stabilizer.
Any nontrivial subgroup would contain an order-two translation.
Such a translation either changes the common first coordinate
or moves the second one by \(Q/2\), outside its interval of
length 14. This gives degree \(Q^2\) even for one requested
class. The degree refers to a complete normalized series.
Individual samples admit the projection below.

## Recovering an individual unnormalized coefficient

At period \(q'>s>0\) collapse the first coordinate by putting
\(B_j^*=\sum_{i<q'}N_{ij}\). These are independent over \(K\)
since they are disjoint sums from a basis. Formula (1) gives
\[
 \sum_{j<q'} B_j^* S^j=\mathcal H(0,w)=V(w)C(0,w).
\]
Only the vector \(Z\) is needed for this normalized series over
\(K\). Each \(B_j^*\) has degree exactly \(q'\) by cyclic
translation. The numerator of \(B_s^*\) begins at \(Y\)-degree
at least \(s\), and \(D(z,0)=1\). Thus \([Y^s]B_s^*=[Y^s]D\)
as an entire polynomial in \(z\).

The single Hasse coefficient \(h_s=[w^s]\mathcal H(0,w)\)
works as well,
\[
                  [z^rY^s]D=[z^rY^s]h_s .
\]
Indeed the numerator weights each \(Y^j\) by
\(\binom js\), zero for \(j<s\) and one for \(j=s\).
Take \(q'=2^{\operatorname{bitlength}(s)}\). By Lucas' theorem
\(h_s\) is the sum of the \(B_j^*\) for which the set bits of
\(j\) include all those of \(s\). This support contains \(s\)
and lies entirely in the upper half of the residues. Its
translation stabilizer is trivial since every nontrivial
subgroup contains the shift by \(q'/2\). Thus \(h_s\) also has
degree exactly \(q'\).

At the target, the two requests for \(u=5\) have
\(q'=4Q=2^{166096403}\). All 24 requests for \(u=21,29\) have
\(q'=16Q=2^{166096405}\). Truncating the longer Witt vector
gives the shorter one.

### Cost of the diagonal in the Y projection

On terms with \(Y\)-degree at least \(w\)-degree define
\[
 \operatorname{Diag} f=
 \sum_{n<q'}T^n[Y^n w^n]f\pmod{T^{q'}} .
\]
This is a ring homomorphism on that cone. A product has
equal degrees only when each factor does. The units in use
have constant one and their inverses respect the cone.
Consequently
\[
 \operatorname{Diag}\mathcal H(0,w)=D(z,T),\qquad
 \operatorname{Diag}V(w)=\mathcal E(zT)^{\kappa_1}.
\]
The second equality uses \(v=1\) as the only possible source
of positive equal degrees in \(D_{\rm wt}(zS,Y)\). Hence
\[
 \boxed{\operatorname{Diag}C(0,w)=
           \prod_{v\ge2}\mathcal E(zT^v)^{\kappa_v}
           \pmod{T^{q'}}.}
\]
All factors past the first occur on the very diagonal needed
for the extraction. Directly expanding this polynomial correction
would reintroduce their cost.

### Projecting onto z alone

Interchanging the roles of the two indices in the argument
for \(h_s\) gives
\[
 [z^rY^s]D=[z^rY^s p^r]U(p),\qquad
 [K([p^r]U):K]=2^{\operatorname{bitlength}(r)}\quad (r>0).
\]
Now the vector \(X\) suffices. In this direction \(C(p,0)=1\).
The input \(A\) to (2) already encodes the entire block through
the chosen \(z\) precision. With \(A_i\) its Witt coordinates,
\[
          \boxed{D(z,Y)=\prod_{i=0}^{b-1}
             \mathcal E\!\left(z^{2^i} A_i(Y)\right)
                    \pmod{z^{2^b}} .}
\]
To verify the identity, lift the sum defining \(A\) to Witt
vectors over \(\mathbf Z_2[[Y]]\). Its ghost polynomials satisfy
\[
       \sum_{i=0}^j 2^i A_i(Y)^{2^{j-i}}
                 =\sum_v\kappa_v Y^{v2^j}.
\]
After division by \(2^j\), these are precisely the coefficients
at \(z^{2^j}\) in the logarithms of the two products. All other
positive logarithmic coefficients vanish. Exponentiate and
reduce the integral products modulo two. Conversely, after
dividing out the factors with index below \(i\), the coefficient
of \(z^{2^i}\) is \(A_i\). Thus this route compresses the number
of factors into \(b\) power series. It still needs a method for
extracting the specified \(Y\) coefficients from their products.
The degree reductions alone give no measured speedup for primality
testing.

## Checks

The replay multiplies binary Artin–Hasse factors through
\(Y^{39}\) to form the correction in (1) and check the degree
bound and the exact leading terms. At periods \(2,4,8\) the largest observed degrees in \(z\)
are \(1,5,21\). The diagonal of \(C(0,w)\) matches the product
with \(v=1\) removed through degree \(q-1\).

At \(Y\)-precision 128 the replay reconstructs \(D,D_{\rm wt}\)
from the two lifted ghost sums and compares with the direct
products. All \(4,16,64,256\) disjoint joint numerators at periods
\(2,4,8,16\) respectively are nonzero and their normalized sums
are one. The Hasse projections reproduce all 128 rows and all
128 columns. Direct \(Y\)-residue extraction at period \(16Q\)
agrees at all 52 requested positions for \(Q=4,8\), including
25 set bits. The script verifies the target counts and degree
exponents using the stable residue pattern for \(Q\ge32\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_joint_witt.py
~~~

One low-priority thread used 0.408 CPU seconds in the script,
1.43 seconds elapsed and 37,617,664 bytes peak resident memory.
