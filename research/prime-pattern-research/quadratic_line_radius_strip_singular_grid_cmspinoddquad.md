# Doubling the four-variable shell

## Protocol · 2026-12-19

Normalize the [four-variable count](quadratic_line_radius_strip_singular_grid_cmspinoddraw.md)
at \(Q=4y,\ H=1\bmod4,\ y=2^h m\) for odd \(m\) prime
to five and \(h\ge1\). Predict a two-branch recurrence
on pairs in \(\mathbb Z[\sqrt{-5}]\), with one inverse
on every oriented child. Test a projection onto the old
ternary tree, its multiplicity at each vector, and an
initial count of \(\sigma_1(m)\) at \(h=1\). Compare the
parity after merging equal states to the square-content
predicate. Seek a low-degree bound jointly in \(h\) and
the exponents of the odd primes of \(m\), with extra
degree loss when adjoints occur in distinct pairs.

Use \(m=1,3,7,9,11,13,17,19\), then
\(21,23,27,29,33,37,49,77\). For \(y\le512\) compare
every tuple against direct enumeration, every inverse
and projection, every normalized ternary vector including
empty fibers, and every signed address through eight
physical bits. Test the coefficient bound by direct
binary expansion. Include controls ignoring the sign
after a step, replacing the weights by one, and using
the ordinary bit. Reject exact identities at the first
mismatch. Price the literal states against one query.
Use a small low-priority local replay.

## Normalization and two integral branches

Put \(\theta=\sqrt{-5}\), \(A=a+b\theta,\ C=c+d\theta\).
Use \(n\) for the field norm and write
\[
 Q=n(A)+2n(C)=4y,\qquad A\bar C=H+W\theta,\qquad
 Z=n(C)-y .
\]
For \(H\) odd, reduction modulo two forces \(a,b\)
odd and \(c,d\) of opposite parity. For \(H=1\bmod4\)
normalize
\[
                   a=1,\qquad b=a-2d\bmod4 .                  \tag{1}
\]
Each choice of independent signs on \((a,c)\) and \((b,d)\)
preserves \(Q,H\). Exactly one choice satisfies (1), since
the residue of \(2d\bmod4\) does not depend on its sign.
This takes one point per orbit of four, giving the requested
integer \(T_1/4\) at each signed label. In this orientation
\[
 H=W=1\bmod4,\qquad
 Z=\begin{cases}-1\bmod4&h=1,\\1\bmod4&h\ge2,\end{cases}
 \qquad 2Z^2+H^2+5W^2=2y^2 .
\]
Indeed \(W-H=(b-a)c-(a+5b)d=0\bmod4\) by (1) and
the opposite parities. Also \(n(C)=1\bmod4\).

For \(e=\pm1\) take
\[
 \boxed{\displaystyle
      A'=(1+\theta)A/2-eC,\qquad
      C'=(A+e(1-\theta)C)/2.}                                \tag{2}
\]
Apply a simultaneous sign to \(A',C'\) to make \(a'=1\bmod4\).
The halves are integral by parity. Before that final sign,
\(a'=(a-5b)/2-ec\) and \(b'=(a+b)/2-ed\) are odd
by (1), and \(b'-a'+2d'=4b\). The norm \(Q\) doubles.
The exact induced three-coordinate transfer is
\[
 \boxed{\begin{aligned}
 Z'&=Z+e(H-5W)/2,\\
 H'&=-Z-e(3H+5W)/2,\\
 W'&=-Z+e(H-W)/2 .
 \end{aligned}}                                               \tag{3}
\]
This follows by expanding \(A'\bar C'\) and \(n(C')\).
The ternary equation modulo sixteen gives \(H-W=0\bmod8\)
at \(h=1\) and \(H-W=4\bmod8\) above it. Consequently
\(H'=W'=1\bmod4\) on both branches and \(c',d'\) have
opposite parity. The \(e\) on the second term of \(C'\)
is essential for these signs.

### Unique inverse

Given an oriented child at height at least two, put
\[
       A_0=((1-\theta)A'+2C')/4,\qquad
       C_0=((1+\theta)C'-A')/4 .
\]
Both are integral. In fact (1) and \(H'=1\bmod4\) imply
\(a'=c'-d',\ b'=c'+d'\bmod4\), giving
\(A'=(1+\theta)C'\bmod4\). Recover \(A=A_0,\ C=e C_0\)
with the unique \(e\) making \(\operatorname{Re}(A\bar C)=1\bmod4\).
Finally take the common sign making \(a=1\bmod4\).

To check that the sign choice exists, (2) holds algebraically
before common signs, for either \(e\). Hence \(a=b=c+d\bmod2\).
If \(a,b\) were even, \(c,d\) would have the same parity and
\[
       y=Q/4=(a+b)/2+d=c'+d'\pmod2,
\]
which is impossible since \(y\) is even and the last sum
is odd. Thus \(H\) is odd. Odd \(a'\) in (2) gives
\((a-b)/2=d\bmod2\) and recovers (1). The two common
sign normalizations remove precisely the same ambiguity
in each direction. This proves the disjoint and exhaustive
doubling, beginning at \(Q=8m\). At \(m=1\) the unique
seed is \((a,b,c,d)=(1,1,1,0)\).

## Exact ternary fibers

Set \(z=-Z\) at height one and \(z=Z\) later. The map
\((z,H,W)\) lands in the [normalized shell](quadratic_line_radius_strip_singular_grid_cmspinoddneighbor.md)
\(S_y\). Equation (3) is precisely the
[physical binary transfer](quadratic_line_radius_strip_singular_grid_cmspinoddfold.md)
with branch sign \(-e\). Its rational inverse has only
dyadic denominators, so odd common content is constant
along a path. The following multiplicity holds at every
height for an individual ternary vector:
\[
  \boxed{\displaystyle
       g=\gcd(Z,H,W),\qquad
       \#\text{normalized lifts}=\sum_{j\mid g}\chi_{-5}(j).}  \tag{4}
\]
Here \(\chi_{-5}\) is multiplicative with prime values
\((-5/p)\) on odd integers prime to five. The integer
\(g\) is odd and divides \(y\), so \(5\nmid g\).

For a direct proof put \(U=2(y-Z),\ V=y+Z,\ T=H+W\theta\).
We need \(n(A)=U,\ n(C)=V,\ A\bar C=T\), with \(UV=n(T)\).
First let \(I=(A,C)\) be the common ideal and \(j=n(I)\).
Then \(j\mid U,V\) and \(T\in I\bar I=(j)\), so \(j\mid g\).
Remove \(I\) from the two principal ideals. The coprime
remainders have norms \(U/j,V/j\) and their product after
conjugating the second is \((T/j)\). If a prime divided
\(g/j\), it would occur in both norms. Coprimality forces
it to split, with opposite places in the two ideals.
After conjugation only one place occurs, contradicting
divisibility of \(T/j\) by this rational prime. Thus \(j=g\).

Conversely, choose any ideal \(I\) of norm \(g\).
There is a unique coprime pair of ideals \(J,K\) with
norms \(U/g,V/g\) and \(J\bar K=(T/g)\). At primes of
just one norm the whole local factor is assigned to it,
with conjugation for the second. A prime dividing both
norms is odd and away from five. The two coefficients
of \(T/g\) cannot both vanish there, since a simultaneous
divisor of \(U/g,V/g\) divides \(Z/g\). Thus the prime
splits and the single place dividing \(T/g\) is divided
between \(J,\bar K\) in the required exponents.

The ideal \(IK\) is principal because its norm
\(V=1\bmod4\). Indeed the nonprincipal class of
discriminant \(-20\) represents odd norms by
\(2r^2+2rs+3s^2=3\bmod4\). Choose its generator \(C\)
and set \(A=T/\bar C\), generating \(IJ\).
Only the simultaneous unit signs remain. The equalities
\(W=H=1\bmod4\) force \(b=a-2d\bmod4\) for opposite
parities \(c,d\), so exactly one common sign satisfies
(1). Counting the ideals of norm \(g\) gives (4).

Summing the weight over vectors reproduces the
[common-content convolution](quadratic_line_radius_strip_singular_grid_cmspinoddmass.md)
at each \(H\). For the entire seed shell the
[odd seed formula](quadratic_line_radius_strip_singular_grid_cmspinoddstart.md)
has local series \((1-\chi_{-5}(p)t)/((1-t)(1-pt))\).
The factor from (4) is \(1/(1-\chi_{-5}(p)t)\) when
summing over vectors divisible by each \(j\), since
division by the signed scalar \(\widehat j\) preserves
the ternary orientation. Consequently
\[
       \#\text{seeds}=\sigma_1(m),\qquad
       \#\text{tuples at height }h=2^{h-1}\sigma_1(m).
\]
Modulo two, (4) retains exactly the vectors with
**square common content**, including content one.
Thus the raw query can be evaluated by starting (3)
on those ternary seeds alone. The content depends on
all three coordinates. The common divisor of \(H,y\)
alone does not specify the weight of a given vector.

## Joint cancellation at low degrees

Over the binary field write
\[
  G(t)=\sum_{\rm normalized\ tuples}(1+t)^{(H-1)/4},\qquad
  L=h-1+\sum_{p^j\parallel m}\epsilon_p(2^{v_2(j+1)}-1),
  \qquad
  \epsilon_p=\begin{cases}2&p=1\bmod4,\\1&p=3\bmod4.\end{cases}
\]
Then \(\operatorname{ord}_t G\ge L\). This statement
concerns the raw count with no additional odd strike.
To prove it start at the full ternary shell \(S_{2^h}\).
Its sum of every binary binomial polynomial of total
degree below \(h-1\) vanishes. For \(h\ge2\) this is the
three-variable minimum-degree argument of the
[odd-start transfer](quadratic_line_radius_strip_singular_grid_cmspinoddstart.md).
The coordinates there are \(U_1,V_1,Z_1\). In the
[dyadic affine coordinates](quadratic_line_radius_strip_singular_grid_cmspinoddskip.md)
the same point is \((Z_1,U_1+V_1-2,1-U_1)\).
Integral affine substitutions preserve this degree
filtration by binomial expansion. At \(h=1\) the starting
bound is vacuous.

Normalize the odd-prime actions by their signed scalars.
For each prime let \(D_p\) denote the sum of normalized
neighbors. The [ternary recurrence](quadratic_line_radius_strip_singular_grid_cmspinoddneighbor.md)
gives the shell generating factor
\((1-\chi_{-5}(p)z)/(1-D_p z+pz^2)\), with \(z\)
tracking the exponent of \(p\). By (4), weighting for
the raw count multiplies this by \(1/(1-\chi_{-5}(p)z)\).
The factors at distinct odd primes commute. Modulo two
the result at \(p^j\) is the coefficient \(U_j(D_p)\)
of \(z^j\) in \((1+D_p z+z^2)^{-1}\). For a variable
\(s\) one has
\[
        U_j(s+s^{-1})=\frac{s^{j+1}+s^{-j-1}}{s+s^{-1}} .
\]
Using \(s+s^{-1}=(s+1)^2/s\) gives
\(\operatorname{ord}_X U_j(X)=2^{v_2(j+1)}-1\).

The difference of each normalized neighbor pullback
\(P\) from the identity lowers binomial degree at least
one. Their number \(p+1\) is even, so \(D_p\) does too.
At \(p=1\bmod4\) the [adjoint pairing](quadratic_line_radius_strip_singular_grid_cmspinoddcommute.md)
has no fixed point. Each pair therefore acts as
\(P+P^{-1}=P^{-1}(P+1)^2\), lowering degree by at
least two. The final signed scalar is affine in the
same coordinates. Applying these bounds to
\(\binom{(H-1)/4}{i}\) and then summing over the
base shell proves the claim for every \(i<L\).

## Checks and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddquad.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddquad.py)
matched 3,302 then 3,179 oriented tuples on 45 then
27 entire shells. All 6,026 inverse edges and ternary
projections passed. There were 5,742 ternary vectors,
141 empty fibers and 752 with more than one lift.
Omitting the second sign changed 3,013 orientations.
All 9,144 bin comparisons and 236 low-degree coefficients
passed. Replacing the weights by one changed 1,433 bin
parities. Timed **.35 M4 CPU seconds**, .37 wall and
20,299,776 bytes peak RSS. These were exact small checks
without a prime search, fitting, target powers or cloud.

For the [unforced 55M draws](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
all primes of \(m\) exceed \(B=2^{20}\), and
\(\log_2 m<110745324\). The number of primitive ternary
seeds is \(\prod_{p^j\parallel m}p^{j-1}(p-\chi_{-5}(p))\)
by removing scalar content from the seed count. It is
at least \(\varphi(m)\ge m B/(B+\omega(m))>m/7\),
where \(\omega(m)\le110745324/20\) and we used consecutive
integers for the worst possible product. Hence even after
merging equal full ternary states the number of surviving
leaves exceeds \(y/14>2^{166490643}\). This counts the
full tree before selecting one address.

At all but a \(2^{-128}\) fraction of starts the extra
two-adic valuation of the unscaled center is at most 127.
Then \(55745323\le h\le55745450\) and
\(h-1\le L\le h-1+2\log_2(m)/20<2^{26}\).
The bound certifies even counts in every signed bin
through 25 bits of \((H-1)/4\), or 27 physical bits.
The unstruck root requires at least 166,490,624 physical
bits. The [28-answer price](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
leaves 6.31727–7.23562 T4-days per answer including
evaluation retries. Even \(10^{15}\) visits per second
allows fewer than \(2^{70}\) visits. The new transfer
does not supply a priced way to evaluate one deep bin.
