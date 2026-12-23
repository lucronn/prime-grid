# Separation at a fixed output by the odd wheel alone

## Scope · 2026-12-19

On the [whole-row wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md),
consider two **different integer contributions to the
same signed slot** \((x,y)\) in the reflected product.
Ask if both input exponents of the first factor can agree
modulo \(M\), allowing independent choices of root signs
at every component of the odd wheel. At the same slot the
other factor then has the same property. Count all positive
labels including the tiny ones. Use no heuristic on primes
or uniformity of coefficients.

**Result.** The probability of any such coincidence over
386 independent whole-row starts and every lift on them
is less than \(2^{-7000}\), unconditionally under exact
uniform sampling. The bound also holds if the 386 starts
have the correct individual marginals without independence.
The proof counts ideal pairs on the population. It gives
separation **within** an exact output. Distinct outputs of
the same cyclic read can still cancel. Finding even one
contributing section remains unpriced.

## Parameters and normalization

Write
\[
 K=166490646,\quad d=111490646,\quad D=2^d,\quad q=2^{16},
 \quad r=175/1024,\quad \ell=47693,\quad
 T'=M2^{K-\ell},\quad X=(T')^2,\quad Y=2^{2K+1}.
\]

Here \(M\) is the [original wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
of 3,263 odd primes \(\pm1\bmod8\) through 65,536 and 89
primes \(\pm3\bmod8\) from 5 through 1,024. These counts
and \(2^{47692}<M<2^{47693}\) use the small sieve of
the [section replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections.py).
They can also be checked by discarding multiples of each
prime through 256, keeping that prime itself, and taking
the bit length of the product of the retained primes in
the indicated classes. The local acceptance density is
\[
 \delta=\prod_{p\mid M,\ p\ {\rm split}}(1-1/p)^2
             \prod_{p\mid M,\ p\ {\rm inert}}(1-1/p^2)
      \ \ge\ \prod_{j=2}^{65536}(1-1/j)^2=2^{-32}.
\]
Split and inert here refer to \(F=\mathbb Q(\sqrt2)\).

Choose \(y\) even, prime to three, in \([rT',T')\), and
\(0<x_0<R'=T'/q\) with \(x_0=1\bmod4\),
\(x_0^2=1+2y^2-D\bmod2D\), and \((2y^2-x_0^2,M)=1\).
For each \(y\) the oriented low root is unique modulo
\(D\), by the two-adic square criterion and the choice
of sign modulo four. The two coordinates run over full
periods modulo \(M\) in the successive lifts by \(6D\)
and \(D\) after fixing \(y\bmod 6D\) and its oriented
root modulo \(D\). At split primes both linear factors must
be nonzero, at inert primes just the origin is forbidden.
This gives exactly
\[
             H=\frac{(1-r)\delta X}{3Dq}>
                      2^{2K-d-52}                                \tag{1}
\]
equally likely starts. A signed position \(x=x_0+iR'\)
with \(|x|<\sqrt2 y\) has
\[
                N=2y^2-x^2<Y,\qquad N=-1\bmod D .
\]
We use only this weaker absolute congruence for counting.
Every exact \((x,y)\) determines a unique start. Lifting a
cyclic address can only remove positions from the root read.

## From contributions to four possible local vanishing conditions

Use \(\pi=\sqrt2,\ \epsilon=1+\pi,\ \eta=\sqrt{-3}\),
\(\omega=(-1+\eta)/2,\ E=F(\omega)\). A bar fixes \(F\)
and negates \(\eta\). The ring of integers has basis
\((1,\omega,\pi,\pi\omega)\) by coprimality of the two
quadratic discriminants. It has class number one. Indeed
its absolute discriminant is 576 and the Minkowski bound
is \(36/\pi_{\rm circ}^2<4\), where \(\pi_{\rm circ}\)
is the circle constant. There is no ideal of norm two
or three, by the irreducible quadratic at the other
quadratic field in each case. The units of relative norm
one are the six roots of unity \(\mu_6\), by the unit-circle
criterion and the three quadratic subfields. Every unit
is a product of one of these and a power of \(\epsilon\),
since its relative norm is a totally positive unit in \(F\),
hence a power of \(\epsilon^2\).

In the [reflected product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
an integer contribution uses two pairs of coordinates
\((a,b),(c,e)\) with \(a,c>0\) odd and \(b,e\) even.
Put
\[
 L(a,b)=a^2+b^2,\quad W(a,b)=b^2+2ab-a^2,\quad
 U=a+b+\pi b,\qquad V=c-e+\pi c .
\]
The two exponents before reflection in each copy of \(G\)
are \((L-1)/4,(W+1)/8\). The total first index is the
sum with weights \(1,3\), the second with weights \(1,-3\).
In the original coordinates \(L_1+3L_2=2y\) and
\(W_1-3W_2=2x\). Expanding the squares yields
\[
 U^2=(2L_1+W_1)+(L_1+W_1)\pi,\quad
 V^2=(2L_2-W_2)+(L_2-W_2)\pi,\quad
 \gamma=(U+\eta V)/\pi,\quad
 \gamma\bar\gamma=\epsilon(x+\pi y).
\]
Here \(\gamma\) is integral and congruent to one modulo
\(\pi\). In fact \((U+V)/\pi\) has odd constant coordinate
\(b+c\), and \(2V/\pi\) is a multiple of \(\pi\).
The absolute norm of \(\gamma\) is \(N\).
If two contributions have the same principal ideal,
their generator quotient has relative norm one and is one
modulo \(\pi\), hence is \(\pm1\). The same statement
holds after conjugation. The four signed choices of \(U,V\)
give exactly one oriented pair, because the coordinate
maps are invertible and \(a,c>0\). Thus a distinct pair
cannot be accounted for by either a common sign or a unit
rotation.

Take a pair \(\gamma,\gamma'\) at the same exact output.
Remove the greatest common ideal from \((\gamma),(\gamma')\).
The quotients are relatively prime and have the same
relative ideal norm, so are conjugate by local ideal
factorization. Consequently
\[
                     \gamma=A B,\qquad
                     \gamma'=\pm\bar A B .                       \tag{2}
\]
Indeed choose \(A\) generating the first quotient and set
\(B=\gamma/A\). The residual unit between \(\gamma'\)
and \(\bar A B\) has relative norm one. Rescaling \(A,B\)
by opposite unit roots changes that unit by a square,
enough to reduce it to \(\pm1\). Neither \(A\) nor \(B\)
is real or purely imaginary, as otherwise (2) would
give the same oriented contribution. Write
\(2A=A_0+\eta A_1,\ 2B=B_0+\eta B_1\) in
\(\mathcal O_F\). All four components are nonzero.

There are \(2\cdot3263+89=6615\) distinct prime ideals
\(\mathfrak p\) of \(F\) over \(M\). Suppose the two
input exponents agree modulo \(M\). Equivalently
\(U'^2=U^2,\ V'^2=V^2\bmod M\) by the invertible
changes above and the fixed output. At each \(\mathfrak p\)
one may take separate signs for \(U,V\) over the residue
field. Thus \(\gamma'=\pm\gamma\) or
\(\gamma'=\pm\bar\gamma\bmod\mathfrak p\mathcal O_E\).
The two factors in (2) are units in that algebra because
\(N\) is a wheel unit. Cancellation shows that at least
one of
\[
                A_0,\quad A_1,\quad B_0,\quad B_1
\]
vanishes modulo \(\mathfrak p\). The assertion remains
true when a coordinate of \(U,V\) vanishes in the residue
field and its sign is ambiguous.

Choose one of the four vanishing conditions at each
place. There are at most \(4^{6615}=2^{13230}\)
assignments. Write \(D_A,D_B\) for the products of
the norms of the places assigned to either component
of \(A,B\), respectively. Then
\[
                           D_A D_B=M^2.                           \tag{3}
\]

## Counting weights and elementary moments

For a fixed assignment use dyadic bins
\(a=|{\rm N}_{E/\mathbb Q} A|\in[S,2S)\),
\(b=|{\rm N}_{E/\mathbb Q} B|\in[T,2T)\), with \(S,T\)
powers of two. Exchange the two roles for the estimates
if necessary to have \(S\le T\), retaining their original
order for reconstructing the pair. Write \(w_S(a),w_T(b)\)
for the number of ideals with a generator satisfying the
indicated conditions, including nonvanishing of its two
components. Use each ideal only once. The bound will cover
all pairs with
\[
                        ab=-1\bmod D .                            \tag{4}
\]

For each pair of ideals, their product fixes the relative
norm ideal \((x+\pi y)\) of the slot. Its generators of
norm \(-ab\) positive at the first embedding differ by
powers of \(\epsilon^2\). Their heights have the form
\(\sqrt{ab/2}\cosh((2j+\theta)\log\epsilon)\) for a
fixed real \(\theta\). The allowed absolute arguments
on either half-line have width at most
\(\operatorname{arcosh}(1/r)<3\log\epsilon\).
This uses \(\cosh(a+b)\ge\cosh(a)\cosh(b)\)
for nonnegative \(a,b\) and \(\cosh(3\log\epsilon)=5\sqrt2\).
There are at most two choices on each half-line,
hence at most four different starts to count. We
only need existence of a collision at a start.

The ordinary divisor function \(d_j(n)\) counts
ordered \(j\)-factorizations into positive integers.
The following bounds hold on either bin:
\[
        w_S(a)\le d_4(a),\qquad
        \sum_a w_S(a)\le 2^{24} S/D_A .                          \tag{5}
\]
The first follows by local degree four. For the second,
balance a witness for each ideal by multiplying by a
real unit. This preserves every assigned condition. The
two absolute complex embeddings can have ratio between
\(\epsilon^{-1}\) and \(\epsilon\), since the ratio
changes by \(\epsilon^2\) at a step. They then have
size at most \(2(2S)^{1/4}\). The two real embeddings
of each component of \(2A\) are bounded by \(8S^{1/4}\).
For a nonzero component constrained to an ideal of norm
\(J\), any two distinct possibilities are separated by
at least \(\sqrt J\) in the sup norm since the difference
has norm a nonzero multiple of \(J\). Also
\(\sqrt J\le8S^{1/4}\) whenever one such point exists.
Packing disjoint sup balls gives at most
\((1+16S^{1/4}/\sqrt J)^2\le 576 S^{1/2}/J\) choices.
Multiply the two bounds. This is where excluding identical
contributions is essential. For later use the four integral
coordinates of a balanced generator in our basis are also
bounded by \(8S^{1/4}\), by writing \(2A=A_0+\eta A_1\)
and using the two real embeddings.

We use
\[
 d_j(n)^k\le d_{j^k}(n),\qquad
 \sum_{n\le Z} d_j(n)\le Z(1+\log Z)^{j-1},\qquad
 \sum_{n\le Z}d_j(n)/n\le(1+\log Z)^j .
\]
For the first inequality align the \(k\) weakly increasing
lists assigning copies of a prime to the \(j\) factors.
Counts of the resulting \(k\)-tuples recover the marginal
lists. The other estimates follow by summing reciprocals.
For \(Z\le 2Y\), \(1+\log Z<2^{28}\). In particular
\[
 \sum_a w_S(a)^2\le2^{421}S,\qquad
 \sum_a w_S(a)^2
 \le \left(\sum_a w_S(a)\right)^{2/3}
           \left(\sum_a w_S(a)^4\right)^{1/3}
 \le 2^{2400}S D_A^{-2/3}.                                      \tag{6}
\]

We also need a uniform elementary progression bound. For
\(2^{221200000}\le Z\le 2Y\) and any odd residue \(v\bmod D\),
\[
             \sum_{\substack{n\le Z\\ n=v\bmod D}}d_4(n)
                   \le 2^{1900}Z/D .                            \tag{7}
\]
Remove the prime copies above \(Z^{.04}\), at most 25.
Group the rest greedily into products at most \(Z^{.45}\).
Each completed group except the last exceeds \(Z^{.41}\),
so there are at most three groups. By submultiplicativity
the largest group divisor weight cubed, times \(4^{25}\),
bounds \(d_4(n)\), taking a unit group if needed. Thus
\(d_4(n)\le 4^{25}\sum_{h\mid n,\ h\le Z^{.45}}d_{64}(h)\).
Only odd \(h\) occur, and they give at most \(2Z/(Dh)\)
multiples on the progression since \(Z^{.45}\le Z/D\).
Summing proves (7). For
\(Z_0=Y2^{-200000}\) one can use \(d_8\) instead with
the same bound: take cutoff \(Z_0^{.60}\), at most two
groups, prefactor \(8^{25}\), and again \(d_{64}\).
Here \(Z_0^{.60}\le Z_0/D\). Thus all collisions with
\(N\le Z_0\) cost at most \(4\cdot2^{1900}Z_0/D\) starts
before any assignments, by summing the unrestricted two
ideal weights \(d_4*d_4=d_8\).

For the remaining bins
\[
                  2^{332781291}<ST<Y .                          \tag{8}
\]
Indeed \(4ST>N>Z_0\). There are fewer than \(2^{58}\)
ordered pairs of dyadic bins.

## Balanced bins and one-sided restrictions

In every case we will bound the number of ideal pairs
for a fixed assignment and bin pair by
\[
                         2^{-22000} ST/D .                       \tag{9}
\]
If \(S\ge D\), group (4) by the two odd norm residues.
The map \(a\mapsto-a^{-1}\bmod D\) permutes them.
Within one residue each bin contains at most \(2S/D\)
or \(2T/D\) integers. Cauchy on each residue, then
on the outer sum, and (6) give at most
\[
    2^{2401}\frac{ST}{D}(D_A D_B)^{-1/3}
             =2^{2401}\frac{ST}{D} M^{-2/3},
\]
which implies (9). If \(S<D\), then \(T>2^{221290645}\)
by (8). If \(D_A\ge M\), apply (7) to \(b\) at each
fixed \(a\), then (5). This costs at most
\(2^{1925}ST/(D D_A)\), also sufficient.

It remains to consider \(S<D\) and \(D_B\ge M\).
A direct Cauchy estimate on all individual norm classes
loses a factor \(\sqrt{D/S}\) here. We use two count
estimates for the large box, with overlapping margins.

## A large box with fixed odd residues

Use \(H_E(z)\) for the absolute field norm in the integral
basis above. The conditions on \(B_0,B_1\) allow exactly
\(M^4/D_B\) residue vectors \(z_0\bmod M\), before any
nonvanishing restrictions. Indeed at an odd place the two
components of \(2B\) provide independent field coordinates,
and a prescribed zero costs its residue field size.
Take representatives with coordinates between zero and
\(M-1\). Every balanced generator of a counted ideal is
in one of the boxes
\[
       z=z_0+M k,\qquad -L/2\le k_i<L/2,\qquad
       64T^{1/4}/M\le L<128T^{1/4}/M,                            \tag{10}
\]
where \(L\) is a power of two. Our bounds give
\(2^{55260000}<L<2^{83246000}\). Enlarging to these
boxes is harmless for an upper bound.

The elementary dyadic facts used below can be seen
in the ring \(\mathcal O_2=\mathbb Z_2[\omega,\pi]\).
The unramified part has residue field \(\mathbb F_4\),
and \(\pi^2=2\) gives the uniformizer. A unit has odd
norm. For every integral \(w\), the absolute trace is even,
and \(\operatorname{Tr}(w)/2\bmod2\) is the field trace
of \(w\bmod\pi\) to \(\mathbb F_2\). This follows by
writing \(w=u+\pi v\) over the unramified part. The trace
dual is \(\pi^{-3}\mathcal O_2\): the unramified trace
matrix has odd determinant and the relative trace pairing
in \(1,\pi\) has diagonal entries \(2,4\).

## Transition range \(2^{107000000}\le S<D\)

For each box (10) the number of unit points for which
\(-H_E(z)^{-1}\bmod D\) lies in the interval \([S,2S)\)
is at most \(2 L^4 S/D\). We prove this using the
interval as a whole. A bound this strong for each
individual norm residue is unnecessary here.

Use the ordinary additive Fourier expansion modulo \(D\).
The constant term is \(S/D\), and the sum of absolute
normalized coefficients is at most \(2+\log D<2^{27}\)
by the geometric progression bound. Every nontrivial
character with conductor dividing \(S\) has zero coefficient
because the interval consists of complete periods.
Consider a remaining conductor \(2^e\), so
\(107000000<e\le d\), and an odd numerator. We show
that the corresponding sum over units divided by \(L^4\)
has magnitude at most \(2^{-6600000}\).

Fix the parities of the four coordinates of \(k\), dropping
nonunit patterns. Choose a direction \(w=1\) or \(w=\omega\)
in which the residue of \(w/z\) is a nonidentity element
of \(\mathbb F_4^\times\). There is such a choice since
the two residues are distinct. Keep the other three
coordinates fixed. In the chosen one take each progression
of step \(2^h\), \(h=\lceil e/4\rceil\), within its parity
class. Each has length \(J=L/2^h\). Along it
\(z=z_*+2^h M w t\). Set \(u=Mw/z_*\) in the dyadic ring.
Then
\[
 H_E(z)=H_E(z_*)\big(1+c_1\,2^h t+c_2\,2^{2h} t^2
                          +c_3\,2^{3h} t^3\big)\pmod {2^e}
\]
with \(c_1=\operatorname{Tr}(u)\) even and
\(c_3=H_E(u)\operatorname{Tr}(1/u)\) of valuation one.
Indeed \(u^{-1}\bmod\pi\) is also a nonidentity unit,
of field trace one. The inverse cubic coefficient before
the factor \(2^{3h}\) has valuation one, because
\(-c_1^3+2c_1c_2-c_3\) does. Higher powers vanish by
\(4h\ge e\). Thus the rational cubic phase along this
progression has leading coefficient of reduced denominator
\(2^{e-3h-1}\).

For clarity let \(C_J\) denote its exponential sum and put
\(Q=2^{e-3h-2}\). Two differences with shifts \(i,j\)
give a linear phase of slope \(cij/Q\) with \(c\) odd.
Writing the square of the sum as a sum over its first
shift, applying Cauchy, and then expanding each inner
square over the second shift gives
\[
 |C_J|^4\le 2J \sum_{|i|,|j|<J}
            \min\{J,1/(2\|cij/Q\|)\},
\]
where an integral slope contributes \(J\). The \(i=0\)
row costs at most \(2J^2\). For \(i\ne0\) put
\(Q_i=Q/(Q,i)\). A complete period over \(j\)
costs at most \(J+Q_i(1+\log Q_i)\) by pairing nearest
residues. There are at most \(1+2J/Q_i\) periods to
charge. Also
\(\sum_{0<|i|<J}Q_i^{-1}\le2J(1+\log_2 Q)/Q\)
by summing over powers of two dividing \(i\).
Multiplying out gives
\[
 \frac{|C_J|^4}{J^4}
 \le 100(1+\log_2 Q)
          \left(\frac1J+\frac{Q}{J^2}+\frac1Q\right).
\]
Here \(J>2^{27380000}\) and
\(2^{26749990}<Q<2^{27873000}\), so \(|C_J|/J<2^{-6600000}\).
Summing back over the progressions proves the asserted
Fourier bound. The total error is less than
\(L^4\,2^{27-6600000}<L^4 S/D\), proving the box estimate.

For (4) the unweighted choice of \(a\) in this bin is
unique if present. Thus
\[
 \sum_{\text{(4)}}w_T(b)
 \le 2 L^4\frac{M^4}{D_B}\frac SD
 \le 2^{29}\frac{ST}{D D_B}.
\]
Here and below a sum restricted by (4) uses the current
two bins. To restore \(w_S(a)\), apply Cauchy with
measure \(w_T(b)\). By (6) and (7),
\[
       \sum_{\text{(4)}} w_S(a)^2 w_T(b)
                        \le 2^{2322}ST/D .
\]
Consequently the count with both weights is at most
\(2^{1176}ST/(D\sqrt{D_B})\). Since \(D_B\ge M>2^{47692}\)
this is smaller than (9).

## Short first bin \(S<2^{107000000}\)

For the remaining bins we bound the variance of the large
box over all odd norm residues. This avoids needing a
pointwise estimate near the transition range. All Fourier
sums in this argument are finite counting identities.

For one box put \(H_0=D/(4L)\), a positive integer.
On \(k\bmod D\) use the nonnegative weight
\[
 W(k)=4^4\prod_{i=1}^4
 \left|\frac1{H_0}\sum_{j=0}^{H_0-1}
                 \exp(2\pi_{\rm circ}{\rm i}j k_i/D)\right|^2 .
\]
It is at least one on (10), since the angles there
have absolute value at most \(\pi_{\rm circ}/4\).
The interval in each coordinate is shorter than \(D\).
The normalized additive Fourier coefficients of \(W\)
are bounded by \(2^{16}L^4/D^4\) and supported on
\(|v_i|<H_0\), by expanding the squares.
In particular \(\sum_{k\bmod D} W(k)=2^{16}L^4\).

Let \(f(b)\) be the resulting weight of the residue
\(H_E(z_0+M k)=b\bmod D\), for odd \(b\). For each
multiplicative character \(\chi\bmod D\), extended by
zero on even arguments, write
\[
 S_\chi=\sum_{k\bmod D} W(k)\chi(H_E(z_0+M k)).
\]
Remove the terms of conductors at most eight in the
multiplicative Fourier inversion of \(f\). Their total
absolute contribution at any residue is bounded by
\(2^{19} L^4/D\), using at most four characters and
\(\varphi(D)=D/2\). For the remainder \(f_1\) we claim
\[
 \sum_{b\bmod D,\ b\ {\rm odd}} |f_1(b)|^2
 =\frac{1}{\varphi(D)}\sum_{\operatorname{cond}\chi>8}|S_\chi|^2
 \le 2^{710}D^3 .                                                \tag{11}
\]

### Complete sums in the four integral coordinates

For a conductor \(P=2^j\ge16\), view \(\chi\) as primitive
modulo \(P\). For an integral frequency vector \(v\) let
\(u_v\in E\) be defined by
\(\operatorname{Tr}(u_v z)=v\cdot z\) in the chosen basis.
Consider
\[
 G_\chi(v)=\sum_{z\bmod P\mathcal O_E}
  \chi(H_E(z))\exp(2\pi_{\rm circ}{\rm i}\,v\cdot z/P).
\]
The support requires \(u_v\) a dyadic unit. To see this,
addition of any element of \(\pi^{2j-3}\mathcal O_2\)
preserves the norm character. At units the linear norm
increment is divisible by \(P\), since
\(\operatorname{Tr}(\pi\mathcal O_2)\subseteq4\mathbb Z_2\).
Products of two or more increments have valuation at
least \(4j-6\) in powers of \(\pi\). Nonunits stay nonunits.
By the trace dual, the additive character must therefore
have \(u_v\in\mathcal O_2\). If \(u_v\in\pi\mathcal O_2\),
multiply \(z\) by \(1+2^{j-2}\omega\). This fixes the
additive character and changes the norm by a factor
\(1+2^{j-1}\bmod P\) since \(\operatorname{Tr}(\omega)=-2\).
Indeed the linear term is \(-2^{j-1}\), and all higher
terms contain \(2^{2j-4}\), a multiple of \(P\) even
when \(j=4\). For the additive character the change in
its trace numerator is \(2^{j-2}\operatorname{Tr}(u_v z\omega)\),
a multiple of \(P\) by \(u_v\in\pi\mathcal O_2\).
A primitive character is minus one on that factor, forcing
the sum to vanish.

For a unit \(u_v\), changing variables by that unit yields
\[
        G_\chi(v)=\overline{\chi}(H_E(u_v))\,G_\chi(v_*),
                    \qquad u_{v_*}=1 .
\]
All dyadic units here may be reduced modulo \(P\) in the
finite ring. As \(v\) runs over residues, \(u_v\) runs
over the trace dual modulo \(P\) times the trace dual.
There are \(P^4/64\) integral classes and three quarters
of these are units, since the trace dual has index factor
\(4^3=64\) over the integer ring and
\(P\pi^{-3}\mathcal O_2\subseteq\pi\mathcal O_2\).
Additive Parseval bounds \(\sum_v |G_\chi(v)|^2\le P^8\).
Thus \(|G_\chi(v_*)|<16P^2\).

### Summing the dual norm values

Insert the Fourier series of \(W\) in \(S_\chi\).
The norm character is periodic modulo \(P\), so only
frequencies \((D/P)v\) survive, each with multiplier
\((D/P)^4\). Changing variables from \(k\) to \(z_0+M k\)
gives an additive phase independent of \(\chi\) and
replaces \(v\) by \(M^{-1}v\bmod P\). In the unit formula
this last change costs just one factor of absolute value
one depending on \(\chi,M\), common to the entire sum.
Consequently
\[
 |S_\chi|\le
     2^{20}\frac{L^4}{P^2}
     \left|\sum_v a_v\,\overline{\chi}(H_E(u_v))\right| ,
\]
where \(|a_v|\le1\), independent of \(\chi\) at this
conductor, and \(u_v\) is a unit,
\(0<\|v\|_\infty<P/(4L)\). If the range is empty the
contribution is zero. Write \(J=P/L\) in a nonempty range.

We bound the number of ordered pairs of such vectors
with equal norm residue modulo \(P\). The trace matrix
has determinant of absolute value 576. Its two blocks
are \(\left(\begin{smallmatrix}4&-2\\-2&-2\end{smallmatrix}\right)\)
and twice this matrix. Thus \(576u_v\) is integral with
both complex absolute values at most \(2^{16}J\).
Its nonzero integral norm \(n\) is at most
\(Z=2^{64}J^4\). Equal dyadic norm residues still give
equal residues after multiplying by \(576^4\), which is
all that is needed for an upper bound.

At a fixed \(n\) there are at most \(2^{35}d_4(n)\)
such vectors. For each ideal of norm \(n\), generator
sizes at either embedding lie between \(1/(2^{16}J)\)
and \(2^{16}J\), using the lower bound one for the
product of the two sizes. The units described above give
at most \(6(1+2\log(2^{16}J)/\log\epsilon)<2^{35}\)
choices, and the trace map is injective. Since
\(1+\log Z<2^{29}\), Cauchy within each residue class
and the divisor moments show that the number of pairs
is at most
\[
     (1+Z/P)2^{70}Z(1+\log Z)^{15}
                \le 2^{640}(J^4+J^8/P).
\]
Now enlarge the sum of squared absolute values of the
inner character sums to **all** characters modulo \(P\).
Orthogonality, with \(\varphi(P)/\varphi(D)=P/D\),
bounds this conductor's contribution to (11) by
\[
  2^{680}\frac{L^8}{P^4}\frac{P}{D}(J^4+J^8/P)
   =2^{680}\left(\frac{P L^4}{D}+\frac{P^4}{D}\right).
\]
From (10) and \(T<Y\) we have
\(L^4<2^{28}T/M^4<2^{2K+29}<D^3\), since
\(2K+29=332981321<334471938=3d\).
There are fewer than
\(2^{27}\) conductors, proving (11).

### Combining with the small bin

Since \(S<D\) and the bin has length \(S\), the odd
values \(a\) in it give distinct \(-a^{-1}\bmod D\).
For each box evaluate \(f\) at these residues with
weights \(w_S(a)\). The low-conductor part summed over
all boxes costs at most
\[
 \frac{M^4}{D_B}\frac{2^{19}L^4}{D}
           \sum_{a\in[S,2S)} d_4(a)
        \ \le\ 2^{132}\frac{ST}{D D_B}.
\]
The remaining part by (6), (11) and Cauchy costs at most
\[
             2^{566}M^4 D^{3/2}\sqrt S <2^{220930000}.
\]
For the last inequality use \(4\ell=190772\),
\(3d/2=167235969\) and \(\log_2 S<107000000\).
By (8), \(ST/D>2^{221290645}\). With \(D_B\ge M\)
both contributions together satisfy (9).

## Total probability and limitations

Combining all bin pairs, assignments and possible heights
with (1) gives
\[
 \Pr(\text{any coincidence in 386 starts})
 \le \frac{386\cdot4}{H}
   \left(2^{1900}\frac{Y\,2^{-200000}}D+
           2^{58+13230-22000}\frac YD\right)
 <2^{-7000}.
\]
This includes every slot on every queried lift. It is
a count of coincidences of integer contributions before
binary cancellation. The estimate allows independent
sign choices even at different places over one rational
prime. No condition on primality is used. The sampler
error for finite fair ranks, if used, belongs to the
[whole-row price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
separately. The bound gives no time reduction for the
404 requested coefficients.

Paper argument only. The estimates use the existing
small wheel counts. No new arithmetic process or prime
search was used.
