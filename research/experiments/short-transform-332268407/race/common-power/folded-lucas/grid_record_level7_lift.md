# Three unit eigenvalues for every level-seven precision

For the [signed level-seven test](grid_record_level7.md), let
\(q=2^D,\ D=2m+1,\ 3\nmid D\). Use signed traces
\[
 |z|<2\sqrt q,\qquad z=1\bmod4,\qquad 3\nmid z,\qquad
 z=\pm(q+1)\bmod7.
\]
The bit on a set of traces is the parity of the sum of
\(\tau(4q-z^2)/2\), with \(\tau\) the divisor count.
At precision \(P=2^h\ge2\) the cells are \(z=1+4i\bmod4P\).

**At \(D=332192849\) the two rows contain 55 odd cells at
precision 64.** Within each row the bits run left to right in
increasing \(i\) from 0 to 63.

~~~text
z = 5 mod 7   1001011101010010001001011100110010101000000001111011100000011110
z = 2 mod 7   1001011010010000010100100101111000000101000000101111111010000001
~~~

The two \(z=1\bmod256\) cells both have parity one.
The 29 and 26 odd cells give at least 55 different primes in
\(4q-z^2=p d^2\) by the uniqueness argument in the level-seven note.
Their sizes remain open. [Replay](grid_record_level7_lift.py)

For any fixed cell and \(D=6k+1\) or \(6k+5\), its eventual binary
linear recurrence as a function of \(k\) has **exact order \(P\)**
for either sign, and period \(P\). The XOR of the signs has order
\(P-1\) for \(P\ge4\). The formulas below work in the stable range
\(D\ge4P+5\), which at this degree reaches \(P=2^{26}\) in principle.
The replay computes through \(P=64\). The [narrower mixed
stride](grid_record_mixed.md) requires much higher precision.

## The three series

Write \(\mathcal E\) for the binary Artin–Hasse exponential. For
\(E_a:y^2+xy=x^3+a\) take the odd Frobenius root \(\alpha_a\) and
put \(\ell_a=-\log(\alpha_a)/4\). Let \(T_m^\pm\) sum
\(\mathcal E(W)^{\ell_a}\) over the parameters selected by the
above signed trace conditions. Define
\[
 e=\mathcal E(W)^{-\log(\alpha_1)/4},
 \qquad \alpha_1^2+\alpha_1+2=0,\quad \alpha_1\text{ odd},
\]
where \(\alpha_1\) is for \(E_1\) over \(\mathbf F_2\).
Three binary series \(U,C,V\), independent of \(m\), give
\[
 \boxed{\quad T_m^+=U^m(C+V),\qquad
 T_m^-=e^{2m+1}+U^m V\pmod{W^P}.\quad}                          \tag{1}
\]
Here \(U=1+W+W^2+W^3+\cdots,\ C=W+\cdots,\ V=1+\cdots\).
Only the fixed branch is a pure character. The four possibilities
\(\mathcal E^i\bmod W^4,\ 0\le i<4\), all differ from \(U\bmod W^4\).

The replay encodes coefficients at \(W^j\) as bit \(j\).
The values through degree 63 are

| Series | Packed coefficients |
|---|---|
| \(e\) | 8d8e0439f77395a7 |
| \(U\) | b09fad16f59a3a3f |
| \(C\) | a0054106a0334472 |
| \(V\) | f89cf58cc7dba8ab |

For \(a_i=-\log(1+4i)/4\bmod P\), put
\(\mathcal T=\sum_{j\ge0} W^{2^j}\). The bit in cell \(i\) is
\[
 [W^{P-1}](\mathcal T/W)\mathcal E^{-a_i} T_m^\pm .            \tag{2}
\]
Indeed the odd root is the trace modulo \(4P\) and the logarithm
preserves difference valuations on \(1+4\mathbf Z_2\). The reader
on a character \(\mathcal E^b\) is one exactly at \(b=0\bmod P\).
For odd \(b\) use \(\mathcal T\mathcal E^b=W(\mathcal E^b)'\)
and for even \(b\) halve the index using the even section.
At index one the answer is one. The ordinary class-number identity
converts the parameter parities to the divisor-pair parities.
[Orbit lift](proth_diffusion_orbit_trace.md) · [Character reader](grid_igusa_witt.md)

## Rational two-digit transfer

Use the [Tate polynomials](grid_record_level7.md)
\[
 A=1+t+t^2,\quad F=t^7(1+t)^7(1+t+t^3),\quad G=A^{12},
 \quad a=F/G,\quad \psi=t^3(1+t)^2/A^3.
\]
The marked curve is the twist of \(E_a\) precisely when the field
trace of \(\psi\) is one. Take the [Igusa splitting
function](grid_igusa_witt.md#two-transfer-matrices)
\(g(a,W)=\sum_j g_j(W)a^j\). It satisfies
\[
 \operatorname{ord}_W g_j\ge j,\quad g(a,0)=1,\quad
 \prod_{i=0}^{D-1}g(a^{2^i},W)=\mathcal E(W)^{\ell_a}.
\]
Put \(\epsilon^2=0\), let \(U_b\) keep multiples of \(b\) in the
parameter \(t\) and divide those exponents by \(b\). Define
\[
 R(t)=g(a(t),W)(1+\epsilon\psi(t)),\quad
 L(x)=U_2(FR x),\quad B(x)=U_4(FG^2 R(t)R(t^2)x).
\]
Only the parameter is replaced by its square in \(R(t^2)\).
Then \(B\) is the consecutive pair of digits \(F,G\), and
\[
     \operatorname{tr}(L B^m)=T_m^++T_m^-+\epsilon T_m^- .      \tag{3}
\]
To justify this with finite matrices, truncate the source through
degree \(P-1\) and choose \(b=12P+12\). Use the space of rational
functions \(x=f(t)/A^b\) with \(f(0)=0,\ \deg f\le24+2b\).
In the numerator basis each digit is the polynomial transfer from
the level-seven calculation with source \(FR A^b\) or \(GR A^b\).
Indeed \(U_2(H/A^{2b})=U_2(H)/A^b\). The products of \(A^b\)
over a field orbit give one when \(A\ne0\), and the cleared
polynomials vanish at \(A=0\). The alternating digit prefactor is
\(a^{(2q-1)/3}=a^{1/3}\), whose sum against the invariant binary
weights gives the filter \(3\nmid z\). This proves (3). The same
argument in even degree \(2d\) gives \(\operatorname{tr}(B^d)\)
with cubic weight \(a^{(2^{2d}-1)/3}\) on the ordinary marked
parameters. No filter at three is used in that even-degree sum.

## Bounding the poles

Filter the rational space by the exponent \(p\ge0\) of the
denominator \(A^p\) allowed, with numerator degree at most
\(24+2p\) and zero constant term. The polynomial part has dimension 24.
Choose any basis adapted to this filtration and multiply each
basis element of exact pole bound \(p\) by \(W^{\lceil p/12\rceil}\).
For this valuation argument only, substitute \(\epsilon W\) for
\(\epsilon\), keeping precision \(W^{P+1}\) to recover the marker.

An input of pole bound \(p\) receiving total degree \(j\) in
\(W\) from \(R(t)R(t^2)\) has outgoing pole bound at most
\[
        p'=\max(0,\lceil(p+24j-24)/4\rceil).
\]
Indeed the sources contribute at most \(24j\), the factor \(G^2\)
removes 24 and an even section divides pole bounds by two rounded
up. To see the last assertion, clear the denominator to a multiple
of the section index first. At infinity the polynomial growth
bound of 24 is preserved since both digit polynomials have degree
at most 24 and \(a,\psi\) have no pole there. For \(j>0\),
\[
 j+\lceil p/12\rceil-\lceil p'/12\rceil\ge1 .
\]
For \(j=0,\ p>0\) the same gain holds. For \(L\) the bound is
\(\lceil(p+12j)/2\rceil\), giving a nonnegative gain. Thus no
negative powers enter after the change of basis, and the constant
matrix of \(B\) is the following polynomial block plus zeros:
\[
                     B_0 x=U_4(FG^2x).
\]

On \(t,\ldots,t^{24}\) its square has rank three, \(B_0^5=B_0^2\),
and the three simple unit eigenvalues are \(1,\omega,\omega^2\)
with \(\omega^2+\omega+1=0\). The entries are just
\([t^{4i-j}]FG^2\). The three unit lines lift uniquely by Hensel
lifting. On the complementary space the square of the operator
is zero modulo \(W\), so its \(m\)-th power vanishes modulo
\(W^{P+1}\) when \(m\ge2(P+1)\). This proves the stable range.
In particular (3) then depends on only three eigenvalues and
their insertion weights.

## The fixed branch from the dual cyclic isogeny

For the unmarked cyclic subgroup on \(X_0(7)\), put
\[
       s=\frac{t^3+t+1}{t^2+t},\qquad
       a=\frac{s}{(s^2+s+1)^4}.
\]
Indeed the order-three group changing the generator up to sign on
\(X_1(7)\) acts by the unique order-three subgroup of
\(\mathrm{PGL}_2(\mathbf F_2)\) on \(t\). The displayed degree-three
parameter is invariant under \(t\mapsto1/(1+t)\). The two cusps
are \(s=0,\infty\); the Atkin–Lehner involution interchanges them
and hence is \(s\mapsto1/s\) over \(\mathbf F_2\).
It gives \(a(1/s)=s^6a(s)\), preserving the cubic weight in even
degree. The canonical curves on the two sides have equal trace:
the quotient is isogenous over the field, and the canonical twist
is distinguished by the trace being one modulo four.

In any field degree divisible by three, the field size is one
modulo seven. A rational cyclic subgroup with Frobenius eigenvalue
\(\lambda=\pm1\bmod7\) gives three rational marked parameters;
other eigenvalues give none. Under duality the eigenvalue becomes
\(q/\lambda=\lambda\bmod7\), preserving the sign. The same pairing
works for the odd-degree filter at three because that filter
depends only on the trace. The unique fixed parameter is \(s=1\),
giving \(a=1\). Frobenius at \(E_1\) over \(\mathbf F_2\) has
repeated eigenvalue 3 modulo seven, by \(X^2+X+2\). In degrees
divisible by three its power gives \(+1\) in even degree and
\(-1\) in odd degree. For odd degree the filter at three also
keeps \(a=1\). Consequently
\[
 \begin{array}{ll}
 \operatorname{tr}(B^d)=e^{2d} & (3\mid d),\\
 \operatorname{tr}(LB^m)=(1+\epsilon)e^{2m+1} & (3\mid 2m+1).
 \end{array}                                                     \tag{4}
\]
In the second line the marked sum uses the same parameter rule
even though the two opposite trace classes can now have extra
cyclic subgroups. Formula (3) for the requested divisor parities
is used only at \(3\nmid D\).

Write the unmarked unit eigenvalues as \(\lambda_j\) with respective
constant terms \(1,\omega,\omega^2\). From (4), the positive power
sums of the three \(\lambda_j^3\) equal the corresponding powers
of \(e^6\). To justify this at all powers, first fix a precision.
The identity holds for high powers by the pole bound. Each cubed
unit has constant one, hence is periodic at this precision, so
it holds for every positive power. Pass to the limit. Vandermonde
independence over \(\mathbf F_4((W))\) now shows that each distinct
base occurs with even multiplicity among the three cubes and
\(e^6\). Conjugation fixes the first eigenvalue and exchanges the
other two, forcing
\[
            \lambda_1=e^2,\qquad \lambda_2=\omega U,\qquad
            \lambda_3=\omega^2 U,\qquad U\in\mathbf F_2[[W]] .
\]
Here a unit with specified constant term has at most one cube
root with a given constant term.

The eigenvalues themselves have zero \(\epsilon\) derivative.
Indeed the marker in the even-degree trace at every odd \(d\)
vanishes. For \(3\mid d\) this follows from (4). Otherwise set
\(Q=2^d\). A marked minus contribution needs integer trace
\(Z=-(Q^2+1)\bmod7\) in the field of size \(Q^2\).
By the [cubic trace classification](grid_cube_trace.md), a nonzero
cubic sum at a given \(Z\) requires either \(Z=x^2-2Q\) or
\(Z=2Q-3x^2\). Seven is prime to the field characteristic, and
\(Q^2\ne1\bmod7\), so the marked multiplicity depends only on the
trace. The required congruences become
\[
        x^2=-(Q-1)^2\quad\text{or}\quad 3x^2=(Q+1)^2\bmod7 .
\]
Both fail since \(Q=2,4\bmod7\) and \(-1,3\) are nonsquares.
Thus for every sufficiently large odd \(d\) at fixed precision
\(\sum_j\lambda_j^{d-1}\partial_\epsilon\lambda_j=0\).
Taking three consecutive odd powers gives an invertible Vandermonde
matrix since the \(\lambda_j^2\) have distinct constant terms.

Finally let \(c_j^\pm\) be the weights of \(\lambda_j^m\) for each
sign. They are obtained by inserting \(L\) in the trace, or taking
the coefficient of \(\rho\) in the corresponding eigenvalue of
\(B+\rho L\) with \(\rho^2=0\). This follows by multiplying the
first-order eigenvector equation by the normalized left eigenvector.
The \(\epsilon\) coefficient gives the minus weight and adding it
to the constant gives the plus weight. For \(m=1\bmod3\), (4)
fixes the two coefficients of \(e^{2m}\) and \(U^m\) separately,
since \(e^6\ne U^3\) by their linear terms. As for the cube sums,
periodicity at every finite precision extends the high-power
equalities to all \(m=1\bmod3\), allowing comparison at \(m=1,4\).
This gives
\[
 c_1^+=0,\quad c_1^-=e,\qquad
 \omega c_2^\pm+\omega^2 c_3^\pm=0.
\]
Thus \(\omega c_2^\pm\) is binary. Write these two binary series
as \(C+V,V\) respectively. For \(m=0,2\bmod3\), the sum
\(\omega^{m+2}+\omega^{2(m+2)}\) is one, proving (1).

## Computing the lift

For each of the roots \(1,\omega\), the replay solves the right
eigenvector equation coefficient by coefficient in \(W,\epsilon,\rho\),
with the original unscaled marker. The coefficient at
\(W^n\epsilon^a\rho^b\) is represented over \(A^{12(n+a)}\).
This bound follows inductively from the source degree and is
preserved by each digit. At a given coefficient the equation is
\[
                 (B_0+\lambda_0)x+c v_0=r ,
\]
where the right side only uses earlier coefficients and \(v_0\)
is the chosen initial eigenvector. On rational functions \(B_0\)
means \(U_4(FG^2\cdot)\). Starting from \(r/\lambda_0\),
sum successive applications of \(T=B_0/\lambda_0\) until the
residual has no finite pole. At pole bound \(p\) the next bound
is \(\max(0,\lceil(p-24)/4\rceil)\). On the polynomial residual
use the projector \(T^2+T^3+T^4\) and the inverse on its complement
given by \(1+T+T^3\), since
\[
 (1+T)(1+T+T^3)=1+T^2+T^3+T^4 .
\]
The projection determines \(c\); the complementary solution
determines \(x\) up to a multiple of \(v_0\). In particular the
computed eigenvalue coefficients are independent of the final
denominator bound once it accommodates these poles. This supplies
compatible unit series over all finite precisions. The first-order
coefficients give \(U=1+W+W^2+W^3\bmod W^4,\ C=W\bmod W^2\)
and \(V=1\bmod W\), independently of the pairing argument.

## Minimal recurrence of an isolated cell

Take \(D=6k+1\) or \(6k+5\) with the choice fixed, and let
\(\Delta\) be the sum of the current value and the next in \(k\).
In (1) applying \(\Delta\) multiplies the \(U\) term by \(1+U^3\)
of order one, and the \(e\) term by \(1+e^6\) of order two.
The common reader in (2) has constant term one. Both sign weights
\(V,C+V\) have constant one. Consequently for every cell, including
\(i=0\), its parity sequence \(f\) satisfies in the stable range
\[
                       \Delta^{P-1} f=1,\qquad \Delta^P f=0.
\]
For the XOR, \(C\) has order one, so \(\Delta^{P-2} f=1\)
and \(\Delta^{P-1} f=0\) when \(P\ge4\).
Since the minimal recurrence must divide the corresponding power
of \(1+X\), these orders are sharp. The least period is the
smallest power of two at least the order, namely \(P\) in each case.
These are eventual recurrence bounds even for a reader asked for
only the zero cell. A computation specific to one exponent can
use other information.

The replay verifies the polynomial rank and annihilator, lifts two
eigenvalues through degree 63, compares all 16 admissible degree
classes at precision eight with the independent marker transfer,
and checks the finite differences at every signed cell through
precision 64. The [projective-slope calculation](grid_record_level7_sphere.cpp)
also reproduced both full rows at the target degree. The lift
replay used about three CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_level7_lift.py
~~~
