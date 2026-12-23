# A theta sum for unordered pairs and a finite obstruction to linear lifts

## Protocol · 2026-12-19

Use the [two-block selector](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryroute.md)
on the extended wheel. Express the exact unordered
off-diagonal correction to the positive count of
\(4u^2+3v^2=N\) by a sum of dilations of a unary
product. Try deleting one residue class of dilations
in characteristic two on physical norms. Give a
cost bound for materializing the remaining dilations,
including the actual target progression and wheel.

Compare a linear combination of the ordinary binary
ideal counts, with periodic coefficients. Allow an
additional periodic offset. Seek an obstruction
at the production size, under the same Dirichlet GRH
assumption as the prime estimate. Test that all
witnesses belong to the stated physical population.

Before the replay, require integer equality of the
unordered correction for every \(N=7\bmod24\)
below 409,600. Compare the shortened parity formula
on all centered physical norms there and through
the full miniature grids
\((M,k,d,s)=(5,6,3,2),(7,6,3,2),(5,7,4,3)\).
Try removing primitivity, omitting the second
residue class on unrestricted inputs, and taking
a coefficient at twice the target of the usual
series square. Demand failures in those controls.
Make a finite linear-lift witness at \(M=5,k=9,d=3\)
using the auxiliary prime 241 and last prime 103.
Use one low-priority process. Reject an identity
on one mismatch. No production powers or fitted
labels.

## One scalar coefficient

Write
\[
 P(z)=\sum_{\substack{u,v>0\ \mathrm{odd}\\3\nmid u}}z^{4u^2+3v^2},
 \qquad C(N)=[z^N]P(z).
\]
This is the [ordinary product](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
with the selector at three already imposed. For the
first block in either two-block plan, form the following
series over \(\mathbb Z/4\mathbb Z\).
\[
 \boxed{\displaystyle
 \Psi(z)=P(z)+
 2\sum_{\substack{r,s>0,\ (r,s)=1\\a=r^2+3s^2=1\bmod24}}P(z^a).}       \tag{1}
\]
For every selected physical \(N=2y^2-x^2=7\bmod24\),
\[
                        [z^N]\Psi(z)=C(N)^2\bmod4.
\]
In the notation of the
[extended wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md), one unweighted
selector is therefore
\[
           [z^X]\Psi(z)\sum_{j\text{ in block one}}z^{X-N_j}\pmod4.
\]
Every occurrence carries its own multiplicity. Sum only
the slots passing both real cuts and the condition at
three. The term \(P(z)\) needs two bits per coefficient.
The other copies of \(P\) and the multiplicities of
their dilations need only one bit each. For the latter
copies a compressed exponent \((b-7)/24\) maps to
\(a(b-7)/24+7(a-1)/24\). This is an affine shift for
each retained \(a\).

## An exact off-diagonal decomposition

First work on **all** positive \(N=7\bmod24\).
For \(a,b\) coprime to six define
\[
 \begin{aligned}
 D_*(a)&=\#\{r,s>0:\ (r,s)=1,\ r\text{ odd},\
            s\text{ even},\ r^2+3s^2=a\},\\
 B(b)&=\#\{u,v>0:\ v\text{ odd},\ 4u^2+3v^2=b\}.
 \end{aligned}
\]
Then the following holds over the integers.
\[
 \binom{C(N)}2=
 \sum_{\substack{ab=N\\a=1\bmod24}}D_*(a)C(b)
 +
 \sum_{\substack{ab=N\\a=13\bmod24}}D_*(a)B(b).                     \tag{2}
\]
In the first sum \(b=7\bmod24\) forces \(u\) odd.
In the second \(b=19\bmod24\) forces \(u\) **even**.
Both use \(v\) odd. The two cases have \(s=0,2\bmod4\),
respectively.

Here is a bijection proving (2). In the Eisenstein ring
\(\mathcal O=\mathbb Z[(1+\sqrt{-3})/2]\), a positive
pair counted by \(C(N)\) is an unordered conjugate pair
of ideals of norm \(N\). For every odd norm the six unit
multiples of a generator have each of the three nonzero
residues modulo two twice, since the residue field is
\(\mathbb F_4\) and a primitive cube root reduces to an
element of order three. The two generators congruent to
one are opposite signs of \(w+v\sqrt{-3}\) with \(w,v\)
of opposite parity. For a norm three modulo four this
forces \(w\) even. At seven modulo 24 its half is odd.
Conjugation and signs give exactly one positive choice.
Neither axis is possible here.

Take two distinct conjugation orbits and representatives
\(I,J\). Remove their common ideal \(G\). Coprime ideals
\(I/G,J/G\) of equal norm must be conjugates \(A,\bar A\),
since at each rational prime only the two distinct split
ideals can occur in such a coprime pair. Call an integral
ideal primitive if no \((m)\), \(m>1\), divides it. Write
\(G=(d)B_0\) with \(d>0\) and \(B_0\) primitive. This gives
\[
                I=(d)AB_0,\qquad J=(d)\bar A B_0 .
\]
Both \(A,B_0\) are primitive and nonunits. If either
were the unit ideal the two original orbits would
coincide. A primitive ideal here is coprime to its
conjugate because all norms are prime to six.

Swapping the two representatives conjugates \(A\).
Simultaneous conjugation conjugates both factors.
Replacing \(J\) by \(\bar J\) interchanges the roles
of \(A\) and \(B_0\), up to conjugation, as the new
common ideal is \((d)A\). Conversely, any such pair
of nonunit primitive ideals with the indicated norm
product gives two distinct orbits. These operations
therefore identify precisely the independent conjugations
and the interchange of the factors.

Exactly one of the primitive norms is one modulo four,
since \(N=3\bmod4\) and \(d\) is odd. Choose that one for
\(A\) and absorb \(d\) into \(B_0\). For \(A\), the
generator congruent to one has odd real part \(r\)
and even second coordinate \(s\). Its primitivity
amounts to \((r,s)=1\). In fact any rational common
divisor is odd, and divisibility by an odd integer
in \(\mathcal O\) is equivalent to divisibility of
both integral coordinates here. A primitive nonunit
cannot have zero second coordinate. Its positive
representative is counted by \(D_*(a)\). The other
ideal has norm three modulo four and gives an unrestricted
positive pair counted by \(B(b)\). Its rational content
recovers \(d\). Both norms are one modulo three since
they are represented and prime to three. This leaves
precisely the two residue patterns of (2).

## Removing one branch modulo two

For \(a>1\), \(a=1\bmod12\), the primitive count is
zero if any inert prime for \(\chi_{-3}\) divides \(a\).
Otherwise it is \(2^{\omega(a)-1}\), by assigning all
of the exponent of each prime to one of its two split
ideals and identifying conjugates. Thus \(D_*(a)\) odd
requires \(a\) a power of one split prime.

For the second sum of (2), an odd \(D_*(a)\) requires
an odd power of a prime \(p=13\bmod24\), since the
square of every unit modulo 24 is one. An odd \(B(b)\)
requires \(b=P h^2\) for a prime \(P=19\bmod24\).
Indeed \(2B(b)=(1*\chi_{-3})(b)\), and its valuation
at two can be one only when exactly one split prime
has odd exponent. All inert exponents must be even.
Both \(p,P\) are inert for \(\chi_8\), and they are
distinct. Their odd exponents in \(N\) contradict
\(N=2y^2-x^2\), since divisibility by an odd inert
prime forces divisibility of both coordinates and
hence even valuation after iteration. The second
sum is therefore even term by term on physical norms.
Using \(C^2=C+2\binom C2\) proves (1).

The discarded branch can be nonzero. At
\(N=1183=7\cdot13^2\) it contributes two. On the
unrestricted domain \(N=247=13\cdot19\) it contributes
one. Dropping the primitive condition in (1) fails
even at the physical \(12775=2\cdot100^2-85^2\).
The extra representation scales \((5,4)\) of 73
by five and couples it to the positive pair for seven.

Squaring the ordinary series and reading the doubled
address also fails. At \(N=103=2\cdot8^2-5^2\),
\(C(103)=1\) but \([z^{206}]P^2=7\).
Distinct summands with average 103 can contribute
even when neither summand is 103.

## Precision and cost of the dilations

Use \(K=166490646,\ d=111490646,\ D=2^d\) and
\(X=(M2^{K-\lceil\log_2 M\rceil})^2\) with the
142,543-prime extended wheel. At an actual target the
indices in the correction of (1) can be restricted to
\[
 \begin{gathered}
 (ab,M)=1,\quad X/(8a)\le b<X/a,\quad
 b=(D-1)a^{-1}\bmod 2D,\\
 a=1\bmod24,\qquad b=7\bmod24 .
 \end{gathered}
\]
An odd coefficient on a dilation requires
\(a=p^e\) for a split Eisenstein prime. With odd
\(e\) the prime is one modulo 24 and exceeds \(2^{23}\).
With even \(e\) the wheel gives \(p>1024\).
In either case \(a>2^{20}\). The odd inner coefficient
requires \(b=P h^2\) with \(P=7\bmod24\) prime, so
\(b>2^{23}\). Hence one can take
\[
       a<2^{332981269},\qquad b<2^{332981272}.
\]
The product address can still require \(332981292\)
bits. These upper bounds concern the indices. The
dilation and inner coefficient weights themselves
are binary. The description via prime powers determines
their support in a proof. The representation formula
in (1) needs no decomposition of the target integer.

Here is a lower bound for a common explicit dilation
table covering the entire accepted population. Under
Dirichlet GRH, fix a prime \(P=7\bmod24\) in
\([2^{64},2^{65}]\). For \(Y=X/P\) let \(a\) range
over primes in \([Y/8,Y)\) satisfying
\[
     a=(D-1)P^{-1}\bmod 2D,\qquad a=1\bmod3.
\]
These are primes one modulo 24. Each \(N=aP\) occurs
in the [centered wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md), since both
primes split for \(\chi_8\). The same real reduction
and conjugate selection apply to these nonsquares.
All wheel factors are excluded. Each such \(N\)
has \(C(N)=2\) and exactly one unordered contribution,
from its own dilation \(a\).

Use the [explicit progression estimate](quadratic_line_radius_strip_grh.md)
at the endpoints. On \([Y/8,Y)\) with modulus \(m\)
the lower is
\[
       \frac{7Y}{8\varphi(m)\log Y}-2\sqrt Y\log Y.
\]
For the initial choice of \(P\) replace \(7/8\)
by \(1/2\), use \(Y=2^{65},m=24\), and the lower
is positive. For the dilations \(m=6D\),
\(Y>2^{332981225}\), \(\varphi(m)=2^{111490647}\),
and \(\log Y<2^{28}\). The error is less than half
the main lower. Thus there are more than
**\(2^{221490548}\) distinct required dilations**
across all permitted starts. This rules out explicitly
listing one item for each globally relevant dilation.
A particular sampled block may touch far fewer of them.
An algorithm would still need to identify the contributing
sections cheaply or sum them implicitly.

## No affine combination of the ordinary quadratic counts

Let \(H\) be any odd multiple of \(3M\) below
\(2^{18000000}\). Consider all real quadratic characters
of conductor dividing \(8H\), including the principal
one, taken at integers prime to \(2H\). Write
\(C_\chi(n)=(1*\chi)(n)/2\), an integer on the
nonsquare units in question. Allow arbitrary weights
and an additive offset depending on the full residue
\(c=n\bmod 2DH\). No expression
\[
             w_0(c)+\sum_\chi w_\chi(c) C_\chi(n)
                                   \pmod4                          \tag{3}
\]
equals \(C(n)^2\bmod4\) on every accepted production
position under Dirichlet GRH. This includes the
[adaptive diagonal counts](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryfive.md) with
their choices made by the wheel signs. The size
allowance can include every odd conductor part
through \(2^{20}\) at once. For example take \(H\)
to be \(3M\) times the product of the odd integers
through \(2^{20}\). The bit upper is
\(2+3106064+20\cdot2^{19}<18000000\).

Fix **any** unit residue \(c\bmod 2DH\) with
\(c=D-1\bmod2D,\ c=1\bmod3\). Take a prime
\(Q_0=1\bmod 8H\) in
\([2^{36500000},2^{36500001})\). For \(j=0,1,2\)
choose primes \(p_j\) in
\[
    [Y_j/8,Y_j),\qquad
    Y_j=X/Q_0^j,\qquad p_j=cQ_0^{-j}\bmod2DH .
\]
To verify existence, the explicit endpoint error
divided by the integral lower is at most
\(4m(\log Y)^2/\sqrt Y\) for either interval shape.
For \(Q_0\) use \(m=8H<2^{18000003}\) and
\(Y=2^{36500001}\). For \(p_j\) use
\(m=2DH<2^{129490647}\) and
\(Y_j>2^{259981288}\). In all four applications
\(\log Y<2^{28}\), and the error ratio is below
\(2^{-249900}\). The endpoints are powers of two
or are divided by primes coprime to \(X\), so none
is a prime endpoint.

Each \(p_j\) exceeds \(Q_0\), and both are split in
the real field. Every \(N_j=p_j Q_0^j\) therefore
has a centered occurrence, with \(N_j=c\bmod 2DH\).
In fact it has a primitive occurrence since one can
choose only one of the two ideals over each rational
prime. For every character in (3),
\(\chi(Q_0)=1,\ \chi(p_j)=\chi(c)\), whence
\[
                 C_\chi(N_j)=(j+1)[\chi(c)=1].
\]
The second difference in \(j\) of (3) is zero.
The desired ordinary squares have values \(1,0,1\)
and second difference two modulo four. This proves
the obstruction. It applies to a universal pointwise
affine lift. Block-level cancellations, more general
theta series, nonlinear operations and approximate
routing have separate costs and error questions.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunarylift.py
~~~

All 17,067 integer identities and all 8,753 physical
parity identities passed. The second branch was
nonzero at 124 physical norms. Deleting it before
restricting to physical inputs failed at 1,874
norms. Omitting primitivity in (1) failed at 138
physical norms. The shortened series matched
1,344 complete grid selectors over 6,704 positions,
with 3,347 holes at three. Omitting the correction
changed 621 selectors. The three miniature labels
819,463, 834,583 and 5,982,343 were all 103 modulo
240. They had one, two and three centered occurrences
respectively. All 16 affine maps of the three indices
failed to give the target triple.

The replay took **.08 M4 CPU seconds**, .09 wall,
peak RSS 26,787,840 bytes. The two-block probability
floors and timing thresholds are those of the
[routing calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryroute.md). This
identity supplies an exact alternative input for its
two-bit read. Acquisition of the weighted coefficient
at production scale remains unpriced.
