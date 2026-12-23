# Recovering a signed quartic label from part of an even coordinate

## Protocol · December 20, 2026

The [full coordinate decoder](prime_norm_window_wheel_quarticcrossheight.md)
leaves the cost of acquiring y open. Try to remove many
bits from the input and still recover all labels at once.
The competing approach is to reject empty regions of the
real arc on the modular square-root graph. Start with the
constructive partial-coordinate question. The visible
input is \(y\bmod P\) up to sign, \(P=2^{2a-\ell}\),
\(a\) the strip minimum, \(G\) the height span,
\(X=2^a,\ D=2^\ell\). Use every one of the 633 quartic
rows at each height before TF17.

1. Given the residue, compute both coordinate residues
   up to sign. Write a signed point as \(z_0+P(u,w)\).
   For \(J=\pm2^g,\ 0\le g\le G\), use the words
   \(s=J^3,\ c=vJ^2\) in one common linear congruence.
   Try one scaled five-dimensional reduction including
   an affine coordinate. Prove that under
   \(3\ell+7G+25\le a\) the short span is an affine
   graph of dimension at most two. Require an exact
   certificate that the retained rows contain every
   possible solution. Include all preparation.
2. Aim to skip the height and label loops. Test a
   degree-six identity on a full-rank chart and a
   linear relation on lower-rank images. Use ties of
   two-adic valuations to list possible heights.
   Include the quartic leading term and test the
   cancellation case separately. Check the exact
   norm, both residues and gate on every output.
   Reject the method at any false or lost solution.
3. Use both known positive pairs at height 70, boundary
   residues, deterministic random residues and several
   omission depths. Compare against expanding both
   signs and using the complete-coordinate decoder.
   Compare in both orders at matched depths. Include
   synthetic charts containing actual points to test
   rare ranks separately from true short spans. Compare
   the valuation filter with direct enumeration on
   small polynomial examples including exact cancellation.
   Verify the physical bounds symbolically using small
   exponents. No full-size lattice reduction.
4. Independently challenge the agent's multiplicity
   claim for \(4\ell+11G+25\le a\). In particular,
   denominators in the leading coefficient can obstruct
   base-X separation. Require a proof for collinear and
   noncollinear triples and search for failures outside
   the range. Count signed residues before reporting
   savings. Use one low-priority M4 thread, no GPU
   or cloud, and the full proof and replay calendar.

### Stronger price control

The expansion check passed. It repeats the full-root
work on each lift. Compare also against a single short
two-dimensional direction shared by every label at
every height. Use the Euclidean algorithm on the one
slope modulo \(P/2\), a centered determinant and a
direct integer test of the remaining line. Check both
orders on a held-out strip 111 through 116, omitting
16 low-end height bits from the top of the coordinate
(\(\ell=16\)). Use fresh positive representations from
the prime-researcher agent if available and a fixed set
of axis and random controls. Compare full sets including
all signs. Report a miss-only comparison too. Require
all expected positives to appear. Include the cost of
the common root, reduction and exact replay. No timing
extrapolation to target sizes. Test whether a sharper
triple proof can cover the same omission depth as the
decoder.

## A single affine slice for every label

Take \(T=2^G,\ 1\le\ell,\ 3\ell+7G+25\le a\).
There is an exact decoder of the supplied signed residue
that uses one root, a fixed dimension reduction and a
bounded number of label reconstructions independent of G.
On the physical strip **27,434,237 high bits** relative
to \(2a\) can be dropped. The modulus has exponent
**138,662,167**. At most two positive pairs can occur
in any one such class, as proved below.

Center \(y_0\) up to sign and choose \(0\le x_0<P\)
with \(x_0^2+y_0^2=1\bmod 2P\) by the
[common root](prime_norm_window_wheel_quarticcrossheight.md).
One sign of every possible odd coordinate matches this
root modulo P. For an ordinate congruent to its own
negative, retain both lifts and deduplicate the absolute
points. Use \(z_0=(x_0,y_0)\). Homogenize the offset
with h, so \(z=h z_0+P(u,w)\) at \(h=1\). The norm
equation implies
\[
 x_0u+y_0w\equiv C h+(D/2)(Xs+c)\pmod {P/2},
 \qquad C=(1-\|z_0\|^2)/(2P).
\]
Here \(s=J^3,c=vJ^2,J=t2^g\). The quartic leading
term vanishes in this congruence. The final equality is
\(\|z\|^2=1+X^2c+X^3s+X^4J^4\).

### Certified truncation

Scale \(u,w,s,c,h\) by dividing by
\(2DT^2,2DT^2,T^3,256T^2,1\) respectively. Clear the
denominators with one common power. In normalized units
the required vectors have length at most \(\sqrt5\).
Use FLINT's five-row reduction and check the unimodular
transformation. Retain through the last Gram–Schmidt
length at most \(\sqrt5\), determined by successive exact
Gram determinants. A lattice vector with last nonzero
index beyond this has too large an orthogonal component.
Each retained row has length at most 12, also checked
directly. Indeed size reduction at .51 and the Lovász
condition at .99 give successive squared length ratios
above \(1/2\), so even the sum of all five relevant
squared lengths is at most \(5(1+2+4+8+16)\). For the
row itself the preceding terms have factors at most
\(.51^2\), giving a bound below \(12^2\).

The retained rows project injectively onto \((u,w,h)\).
Otherwise take a minimal dependent set of projected
rows. Use its cofactors on independent columns, including
h if nonzero. When both u and w occur, every cofactor
is divisible by \(D/2\), since modulo this number u
is a fixed linear combination of w and h. Divide these
cofactors by \(D/2\). With only one spatial column
no division is needed. The resulting integral combination
has \(u=w=h=0\). Hadamard on the augmented minors gives
\[
 |s'|\le 8\cdot12^4 DT^7,\qquad
 |c'|\le 8\cdot12^4\cdot256 DT^6.
\]
In particular \(|c'|<X,\ |s'|<X/D^2\). But
\(X^2/D^2\mid Xs'+c'\) and \(D^2\mid X\).
First \(c'=0\), then \(s'=0\), contradicting row
independence. This includes a projected zero row via
the empty minor. The slice \(h=1\) is therefore empty
or an affine graph on at most two spatial dimensions.

### Recovering the labels

Row reduce in column order \(h,s,c,x,y\). If both label
columns are free pivots on the slice, write
\(z=(A+B s+C' c)/d\). The two directions are independent.
Substitution gives six possible powers of J. Their
coefficients are

| degree | coefficient |
| ---: | --- |
| 6 | \(\|B\|^2\) |
| 5 | \(2v B\cdot C'\) |
| 4 | \(v^2\|C'\|^2-d^2X^4\) |
| 3 | \(2A\cdot B-d^2X^3\) |
| 2 | \(v(2A\cdot C'-d^2X^2)\) |
| 0 | \(\|A\|^2-d^2\) |

At a root two nonzero terms must tie for the least
two-adic valuation. For fixed coefficient valuations
this is a breakpoint of the lower envelope of at most
six affine functions of g. There are at most five.
Try \(h_v=\nu_2(v)=0,\ldots,7\), since the gate excludes
zero. At degree four take the smaller valuation unless
the orders coincide, possible for only one \(h_v\).
In that case allow 0 through 15 extra bits and test
the one possible higher cancellation separately. After
removing the common power, invert the odd coefficient
modulo 65,536 and look up the required odd square.
Distinct allowed positive squares differ by less than
65,536. An exact zero removes the term. Thus at most
\((7+17)5=120\) heights need testing. At either sign
the norm is a quadratic in v with positive leading
coefficient. Require integral roots.

If only s pivots, \(dc=A_0+B_0s\). Apply the same tie
rule to degrees 0, 2 and 3, then read v exactly.
If s is fixed there is at most one signed height.
For c fixed read v directly. For c variable with no
spatial kernel use the quadratic above. For a spatial
kernel intersect the resulting line with the actual
circle by a determinant and an integer square root.

One exceptional case has s fixed, c varying, and a
spatial kernel. The full plane then has three retained
rows. Let \(\Delta=\det(u,w,h)\) on these rows,
\(e=2\Delta/D\) integral and nonzero. Let S be the
two determinants replacing u and w respectively by c.
Cramer's rule in the congruence, with s a multiple of
h on the rational span, gives
\(e z_0\equiv S\bmod X^2/D^2\). The same holds at
every actual lift. Both \(\|S\|^2\) and \(e^2\)
are below \(2^{41}D^2T^8<X^2/D^2\) by the three-row
Hadamard bounds. Thus \(\|S\|^2=e^2\) is necessary.
If c also were fixed, S would be zero, excluding the
two-kernel case. Otherwise c on the real plane has
gradient \(2S/(eX^2)\) with respect to z. Any true v
is within \(33/16\) of the value at the origin divided
by \(J^2\), using \(\|z\|<33X^2J^2/32\). Six adjacent
integers suffice. Finally verify integrality, both
residues, nonzero coordinates, gate and norm on every
return. The usual gcd test can follow on those points.

## Why at most two sites share the short residue

Use \(3\ell+7G+25\le a,\ 2\ell+9G+25\le a\) and
\(127+51G\le a\). These all hold physically. For any
proposed triple rebase a to its minimum height, increase
\(\ell\) by twice that change and shrink G by the change.
The inequalities persist. Write \(T_i=2^{g_i}\),
\(V_i=v_iT_i^2,\ S_i=t_iT_i^3\), with \(T_0=1\).
Sign each site to match the common residue pair and
write \(z_i=z_*+P u_i\), where \(z_*\) is the first
site and \(\|u_i\|\le3DT^2\). For \(i=1,2\) put
\(c_i=V_i-V_0,\ b_i=S_i-S_0\). The displacement
equations are
\[
 2u_i\cdot z_*/D=c_i+b_iX+
       (T_i^4-1-\|u_i\|^2/D^2)X^2.                 \tag{1}
\]

### Collinear triples

Write \(u_i=n_i u\) on a primitive integer direction.
Cross multiply (1) by the opposite \(n_i\) and subtract.
The constant is an integer smaller than X in absolute
value and divisible by X. The linear coefficient is an
integer smaller than \(X/D^2\) and divisible by it.
Hence both vanish and so does the quadratic coefficient.
If both \(b_i=0\), then both heights equal the base
and the quadratic relation forces equal displacements.
Otherwise all three \(S_i\) are distinct and
\(u_i/D=\zeta b_i\) for one vector. In particular
\[
 T_i^4-1=A b_i+B b_i^2,\qquad B=\|\zeta\|^2.
\]
At three distinct heights, \(\|z_i\|/X^2\) differs
from \(T_i^2\) by less than .01. Thus for \(T_i\ge2\)
\[
 (T_i^2-1.02)/(T_i^3+1)<\sqrt B<
 (T_i^2+1.02)/(T_i^3-1).
\]
The lower bound exceeds \(.65/T_i\) and for \(T_i\ge4\)
the upper is below \(1.1/T_i\). The two different
dyadic heights give disjoint intervals. With exactly
two heights, one height has opposite signs. Comparing
the equal radii in the quadratic relation forces
\(A=2BS_0\) and \(B=(t^2+1)/(t^4+t^2+1)\), where t
here is the larger height ratio. The squared separation
of the opposite pair divided by \(X^4\) is \(4B\)
or \(4t^6 B\). Its reduced odd denominator is greater
than one, contradicting the dyadic coordinates.

### A rational rotation for noncollinear triples

Let U have rows \(u_i\), \(\delta=2\det(U)/D\) and
\(C=\operatorname{adj}(U)(c_1,c_2)^t\). Modulo \(D/2\)
the two rows satisfy the same linear relation with an
odd coefficient by (1), so \(\delta\) is integral.
Equation (1) gives \(\delta z_*\equiv C\bmod X\).
Here \(|\delta|\le18DT^4,\ \|C\|<2^{12}DT^4\).
Consequently \(\|C\|^2=\delta^2\). Rotate into the
oriented rational orthonormal frame starting with
\(C/\delta\). In this frame \(u_i=(Dc_i/2,w_i)\).
Each rational \(w_i\) has integral square and is an
integer. Now \(\delta=c_1w_2-c_2w_1\).

Write
\[
 z_*=(1+\mu X+\alpha X^2,\ \lambda X+\beta X^2),
 \qquad F_i=T_i^4-1-c_i^2/4-w_i^2/D^2.
\]
Solving (1) gives
\[
 \begin{aligned}
 \mu\delta&=b_1w_2-b_2w_1,&
 2\lambda\delta&=D(c_1 b_2-c_2 b_1),\\
 \alpha\delta&=F_1w_2-F_2w_1,&
 2\beta\delta&=D(c_1F_2-c_2F_1).
 \end{aligned}
\]
In particular \(D^2\alpha\delta,D\beta\delta\) are
integral, \(|F_i|<2^{16}T^4,\ |\mu\delta|<16DT^5\).
Define
\[
 q_2=2\alpha+\mu^2+\lambda^2-V_0,\quad
 q_3=2\mu\alpha+2\lambda\beta-S_0,\quad
 q_4=\alpha^2+\beta^2-1 .
\]
The exact identity after removing X is
\(2\mu+Xq_2+X^2q_3+X^3q_4=0\).
Let \(d=\nu_2(\delta)\le\ell+4G+5\). Multiplying by
\(\delta\), the denominator of \(\delta q_2\) has
two-part exponent at most \(B=\max(2\ell,2+d)\).
Those for \(\delta q_3,\delta q_4\) have exponents
at most \(2\ell+d,4\ell+d\) respectively. Hence
the integer \(2\mu\delta\) is divisible by \(2^{a-B}\)
and smaller in magnitude. So \(\mu=0\).

If \(b_1=b_2=0\), then \(\lambda=0\) and
\(|\alpha|\le2T^2\) from the actual point. The integer
\(D^2\delta q_2\) has magnitude below \(2^{13}D^3T^6\)
and valuation at least
\(\min(a+2\ell+d,2a-2\ell-d)\) by the identity.
Thus \(q_2=0\). Every row then has first quadratic
component \(v_i/2\) and squared quadratic radius
\(1+S_0/X\). This requires \(|v_i|\le2\), leaving
only 1 in the gate and forcing collinearity.

Otherwise put \((b_1,b_2)=g(s_1,s_2)\) with coprime
integer entries after removing the positive gcd g.
Since \(\mu=0\), \((w_1,w_2)=k(s_1,s_2)\) for some
nonzero integer k. Put \(L=c_1s_2-c_2s_1\). Then
\(\delta=kL,\ \lambda=Dg/(2k)\), and
\(|L|g\le1912T^5,\ |k|\le3DT^2\).
The dyadic rational
\[
 4k\delta q_2=8k\alpha\delta+LD^2g^2-4k\delta V_0
\]
has magnitude below \(2^{24}D^2T^8\). Also
\(4k\delta q_3\) is integral and
\(\nu_2(4k\delta q_4)\ge2-4\ell-\nu_2(L)\).
Thus \(4k\delta q_2\) has valuation at least
\(\min(a,2a+2-4\ell-11-5G)\), exceeding its size
bound in bits. So \(q_2=0\).

### The leading denominator needs a separate argument

The preceding low coefficients alone do not permit
dropping the denominator of \(q_4\). An early version
of the argument tried to read \(q_3\) as another
base-X digit. Instead put \(z=\lambda^2>0\) and
\(K_i=4(T_i^4-1)-2V_0 c_i-c_i^2\).
We have \(\alpha=(V_0-z)/2\), and (1) implies
\(4(\beta/\lambda)b_i=K_i+2c_i z-b_i^2/z\).
Eliminating \(\beta/\lambda\) gives
\[
 2(c_1b_2-c_2b_1)z^2+(K_1b_2-K_2b_1)z
     -b_1b_2(b_1-b_2)=0 .
\]
The leading coefficient is nonzero since \(gL\ne0\).
For the positive reduced rational \(z=r/u\), the
rational-root theorem gives \(u\le2^{12}T^5\) and
\(r\le2^{21}T^9\), using \(|K_i|<2^{19}T^4\) and
removing a zero root if necessary. For \(b_i\ne0\)
write \(H=4b_i r u,\ A=K_i r u+2c_i r^2-b_i^2u^2\).
Then \(\beta/\lambda=A/H,\ |H|\le2^{36}T^{17}\)
and \(|A|<2^{54}T^{20}\). The remaining equality is
\[
 X[(V_0u-r)^2 H^2+4ru A^2-4u^2H^2]
    =4S_0 u^2 H^2-8ru A H .
\]
The right side has magnitude below \(2^{127}T^{51}\le X\).
Both sides vanish. Thus \(2\lambda\beta=S_0\) and
\(\alpha^2+\beta^2=1\), forcing the positive rational
z to satisfy \(z^3-2V_0z^2+(V_0^2-4)z+1=0\).
Its only possible positive rational root is 1, which
would give \((V_0-1)^2=3\). This excludes the triple.

The prime-researcher agents independently found the
leading-denominator issue and the rational quadratic.
One supplied the integral rotation and the smaller
omission constraint above. At small heights 12 to 14,
retaining just four low bits merges six genuine pairs
in the zero class and four in the class of four up
to sign. The physical hypotheses matter.

## Replays and price

For a comparison sharing the same root, put \(m=P/2\)
and run Euclid on m and \(-y_0/x_0\bmod m\) until
the remainder is at most \(\sqrt m\). This gives
\(b=(p,q)\) in the homogeneous congruence with
\(|p|,|q|\le\sqrt m\) by the adjacent determinant.
For each label, \(\det(b,(u,w))\) is congruent to
\(-q(C+(D/2)(Xs+c))/x_0\bmod m\). Its magnitude is
below \(m/2\) from the coordinate bounds. Center the
residue, recover \(\det(b,z)\), then use
\((b\cdot z)^2=\|b\|^2N-\det(b,z)^2\). The scan uses
one direction and charges the exact square test only
when the centered residue fits.

* The [implementation](prime_norm_window_wheel_quarticresidue.py)
  matched both signs of every expanded input at depths
  1, 3, 5, 7 and 10 in the strip 69 to 70. All ten
  expected pairs across 52 cases appeared. At depth one
  the reduction cost 29.66% more over three invocations.
  At depth ten, on the two known positive inputs, the
  pooled times were .459122 and .001427 CPU seconds.
  Expansion repeats root work on every high lift.
* The order checks covered 12,906 fourth coefficients,
  including 13 exact cancellations, and 15,360 direct
  polynomial evaluations with 120 planted roots. All
  14 planted chart tests passed. An independent agent
  changed the chart rows by unimodular operations with
  seed 28635 and used all four coordinate signs at
  minima 64 through 70. All 392 recoveries passed.
* An agent supplied fresh positive examples at heights
  111, 113 and 116, negative cubic sign, multipliers
  −34, −130 and −77. Proth witness 3 proves each
  prime, with two-adic orders 223, 227 and 232 in
  \(N-1\). The agent reduced \(3^{(N-1)/4}\bmod N\)
  by Euclid against N through the first remainder
  whose square fits and checked the complementary
  square. The replay verifies each proof, norm and gcd.
  For \(\ell=16\) the held-out scan and affine decoder
  agreed on these three positive, 16 random and four
  boundary inputs. In four paired passes, pooled CPU
  times were **.095699 and .011892 seconds**, 87.57%
  saved or **8.05×**. The positives alone gave 7.60×
  and the random misses 7.98×. The fresh positives
  actually used one retained row. Rare two-dimensional
  behavior is covered by the separate chart tests.
  These are tiny timings conditional on supplied data.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticresidue.py
~~~

Three parent M4 invocations used 2.13 CPU and 2.38
wall seconds, peak 59,228,160 bytes. Separate agent
timings for generation and the planted replay totaled
.48 CPU and .51 wall seconds, peak 56,262,656 bytes.
No cloud, GPU or full physical verdict on this branch.

Even after the reduction, **\(2^{138662164}+1\)** signed
classes of multiples of four remain. No cheap method to
locate occupied classes follows. Keep the quartic price
of 259,378.68 projected years at .500099617650, with
9,306,635 TF17 survivors and full proof and replay.
The [mixed schedule](prime_norm_window_wheel_quarticportfolio.md)
projects 228,403 to 233,079 years at .506294409 with
its separate supply, proof and rate assumptions. Next
test the price of eliminating whole regions of ordinates
even with a free modular emptiness test.

