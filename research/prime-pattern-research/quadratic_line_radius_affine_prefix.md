# Predicting a low coordinate from the whole seed

## Protocol · 2026-12-18

Use the [balanced prefix](quadratic_line_radius_occupancy.md)
\(h=K^{4/3}\) and every bit of the random index
\(i\) with \(u=u_0+2i\). Try an arbitrary affine
guess \(y=si+r\bmod h\), also allowing \(x\) or
an integral transverse coordinate
\(z=\lambda x+8\mu y\). Count *all* true points,
including composites, on *all* 8,192 positive odd
slopes and 1,024 independent batches.

* Bound wraps by scaling the guess with a short
  integer. Each resulting ordinary line cuts a
  positive definite norm. Try using the common
  ideal gcd estimate after the slope is fixed.
  Require a uniform probability below \(2^{-330000}\)
  for the direct \(y\) guess, with coefficients
  of arbitrary size chosen before seeing that seed.
  Include coefficients that differ by batch and
  by slope. Test simultaneous guesses across every
  \(0<\lambda^2+8\mu^2\le2^{200000}\), one formula
  per direction. Quantify the size of an adaptive
  menu that could still be excluded.
* Use every \(k=3,6,\ L=1,7\), all odd \(u\)
  with positive labels at slopes 1, 3, 5 and 7.
  Use every signed \(x\) representative with
  \(x=1\bmod4\) and positive odd \(y\), and the
  index \(i=(u-1)/2\). Check every slope coefficient
  modulo \(h\) and all intercepts occupied by the
  actual points. Use the coordinates \(y,x,8y,x+8y\)
  and \(3x-8y\), and include imprimitive lifting
  and a deliberately omitted line. At small heights
  compare ordinary lines with direct residue tests,
  check the ideal separation on genuine collisions,
  and require examples of the wrong unscaled
  converse. Use one low-priority core, tiny instances
  and symbolic height bounds, with no new predictive
  labels, cloud, GPU or target powers.

## A full-seed affine prediction

Take \(K=2^{83048208},\ X=2K^2,\ A=X-1,\ h=K^{4/3}\).
On the [complete radius](quadratic_line_radius.md),
\(i\) is uniform on \([0,2^{82292722})\) and \(u=u_0+2i\).
Fix one positive odd slope \(t\) and put \(C=XL^2t^2\).
Write two coordinate choices in a common form
\[
             l z^2+m v^2+E u^2=g A^2,\qquad E=gC .
\]
For a direct \(y\) guess use \(z=y,\ v=x,\ (l,m,g)=(8,1,1)\).
For an integer direction \((\lambda,\mu)\) use
\[
 z=\lambda x+8\mu y,\quad v=\lambda y-\mu x,\quad
 g=\lambda^2+8\mu^2>0,\qquad (l,m)=(1,8).
\]
Then \(|z|<\sqrt g X\). Both signs are allowed in
the bound. Require a point with \(z=si+r\bmod h\)
for arbitrary fixed integers \(s,r\). All bits of
the random seed can enter this equation.

### Replacing the wraps by lines

Take \(G=0\) for the direct guess or \(G=200000\)
for all directions with \(g\le2^G\).
Let \(P=2^{13463625-G/4}\).
Among \(0,s,\ldots,Ps\bmod h\), two fall in
the same one of \(P\) equal consecutive intervals.
Thus \(1\le a_0\le P\) and \(|b_0|\le h/P\)
exist with \(a_0s=b_0\bmod h\).
Every predicted point has \(a_0z-b_0 i\)
in the class \(a_0r\bmod h\).
The number of possible integers in that class
is at most
\[
        1+2P 2^{G/2}X/h+2^{82292722}/P
                    <2^{68829100+G/4}.
\]
This is a counting device. A nonunit \(a_0\)
can introduce false solutions. For a fixed such
integer \(W\), the line is \(2a_0 z-b_0u=2W-b_0u_0\).
Discard lines failing the gcd condition and divide
out the common gcd to get \(az-bu=R,\ (a,b)=1\).

### The common ideal on a line

Set
\[
  q=a^2 E+l b^2,\quad D=a E u+l b z,\qquad
  D^2+m q v^2=q g A^2-l E R^2=N .
\]
If \(N<0\) there are no points. At zero there is
at most one, since \(qu=aD-l b R,\ qz=bD+a E R\).
For \(N>0\), different points give different
algebraic integers \(w=D+v\sqrt{-mq}\). Because the
line is primitive, differences of \((u,z)\) are
integer multiples of \((a,b)\). Thus \(\Delta D\)
is a multiple of \(q\) and every \(w\) lies in one
coset of the ideal \(\mathfrak h=(q,\sqrt{-mq})\)
in the maximal order. Its norm is at least \(q\),
since \(\mathfrak h^2\subseteq(q)\).

As in the [inverse occupancy proof](quadratic_line_radius_occupancy.md),
divide the ideals \((w)\) by their common gcd with
\(\mathfrak h\). The gcd norm of any two distinct
reduced-point ideals is at most
\(4N/N\mathfrak h\le4gA^2<2^{332192836+G}\).
This applies also to distinct elements generating
the same ideal. Enumerate the possible allocations
at prime powers of the common reduced norm up to
and including the first product above the threshold.
If the whole norm lies below threshold, use all
components and allow up to six generators per ideal.

For the crossing component, \(q<2^{194634642}\)
in both cases by \(a\le2P,\ |b|\le h/P\) and
\(E<2^{G+166096417+1510900+28}\). Thus
\(\log_2 N<2^{29}-1\) and its allocation costs
at most 29 bits. The preceding product costs at
most \((332192836+G)/26+356000\) bits by the
[finite divisor estimate](quadratic_line_radius_occupancy.md).
Adding three bits for generators gives at most
13,132,680 or 13,140,372 bits in the two cases.

### Union over slopes, batches and directions

There are \(2^{13+10}\) slope and batch choices.
For the second case the number of directions is
at most \((2^{G/2+1}+1)^2<2^{G+4}\).
Every point determines its seed, and all bounds
are uniform in the affine coefficients. Dividing
by \(2^{82292722}\) gives
\[
\begin{aligned}
 \Pr(\text{any direct } y\text{ match})
 &<2^{68829100+13132680+23-82292722}
   =2^{-330919},\\
 \Pr(\text{any transverse match})
 &<2^{68879100+13140372+23+200004-82292722}
   =2^{-73223}.
\end{aligned}
\]
These bounds include composite labels and every
point before parity cancellation. Allow a separate
formula per slope, batch and direction. Each may
use independent coins or the other draws, since
one can condition on those first. A menu of \(T\)
such formulas per choice multiplies the corresponding
bound by \(T\), even if the final pick within the
menu uses the entire input. This covers an additive
error interval by including its offsets. A rule
that computes unrestricted new coefficients from
its own seed is outside this argument.

The elementary line bound was independently checked
by a prime-researcher for \(y\). The transverse
extension uses the larger ideal above to include
the factor eight. A sharper direct estimate suggested
by the agent would split off exceptional lines with
small \(N\) or large common ideal and use a distance
bound on the others. The estimates here use the
uniform count alone.

## Further reduction of the inverse occupancy ceiling

A second prime-researcher obtained a stronger uniform
result for the [balanced lists](quadratic_line_radius_occupancy.md).
Return to that study's \(F=8p^2+q^2,\ c=h/K\) and
\(M=(cS)^2+F(Ltu)^2\). Here \(q\) denotes the lattice
coordinate. Write \(F=2^{2j}F_0\), where
\(F_0=1\bmod8\) by \(v_2(p)=v_2(q)=j\).
The two terms in \(M\) have even two-adic valuations
when nonzero. At equality their unit parts add
to two modulo eight. Therefore \(v_2(M)\le2j+1\).
The common ideal divides the modulus of norm
\(4c^2 F\), so the odd part of its norm divides
\(F_0\). Its total norm is at most \(2F\).

The reduced norm \(m_0\) now satisfies
\[
      m_0\ge(Ltu)^2/2>X/2^{29}=2^{166096388}.
\]
Let \(T=2h\). Start with \(w=1\) and take whole
prime-power components of \(m_0\) until
\(w>2T^2/m_0\). This is possible since
\(m_0^2>2T^2\). Before the last crossing, if any,
the log of the product is at most 55,365,503 bits.
Repeat the [divisor estimate](quadratic_line_radius_occupancy.md)
at exponent \(1/25\) in place of \(1/26\). The
two integral contributions are below 190,000
and 4,300, as checked with interval arithmetic.

For points agreeing on the allocations at \(w\),
put \(D_0=\log_2(m_0/T)\), \(L_0=\log_2(m_0/w)\).
Pairwise allocation distances exceed \(D_0\)
by ideal separation. The sum over \(r\) points
is at most \(r^2 L_0/4\) by the prime-valuation
threshold cuts. Thus for \(r\ge2\)
\(r(2D_0-L_0)<2D_0\). The factor in parentheses
exceeds one and \(2D_0<2^{29}\) by \(m_0<9hX\).
The log count including the last component and
this residual class is at most
\[
       55365503/25+194300+29+29+3<2410000 .
\]
This improves the original exponent 4,620,000
to **2,410,000** even for the most skew prefix.

### Scattered seed observations

Grant all the low residues, every upper-word carry
for **all** positive \(m<2^{28}\), and now up to
24,510,000 adaptively selected additional seed
bits per batch in at most 2,300 runs. These bits
refer to the remaining 26,927,249-bit seed index.
There are fewer than \(2^{36}\) carry cells.
The [empty path](quadratic_line_radius_occupancy.md)
in one slice has at most \(2^{24510000}\) further
transcripts inside each such cell. Even with every
slope returned at once, at most \(Q\) prefix
queries give first-hit probability below
\[
 Q\,2^{10+36+24510000+2410000+13-26927249}
                   =Q\,2^{-7190}.
\]

For the fallback guess, every leaf leaves a free
contiguous block of at least 1,024 bits, since
\(26927249-24510000>2301\cdot1024\).
For each fixed carry cell run the bit tree with
the cell answer fixed over the whole residual
cube. Its paths give disjoint cylinders there.
If some branches are infeasible, discard them.
Reveal all other free bits in each retained
cylinder. The resulting subcubes have size
\(2^{1024}\) and are disjoint before clipping,
so there are at most \(2^{26927249-1024}\)
per cell. Each becomes one dyadic progression
when intersected with the actual carry interval.
Apply the [progression bound](quadratic_line_radius_reciprocal.md)
with \(l=460\). The ceiling is
\[
 \frac{9.636613}{.3115\cdot440\log2}
   +2^{10+36+920-1024}(1+460\log2)^2
             <.101436 .
\]
Thus even \(2^{7170}\) such queries give success
below .102. A batch computation of a whole set
of prefixes in one query has a different cost
model. The affine prediction result above instead
covers a specific use of all the seed bits.

## Replay and price

The [one-core replay](quadratic_line_radius_affine_prefix.py)
checked 110,800 norm identities and 98,345 occupied
intercepts from 95 miniature points. Among 31,861
nonunit scalings, using the scaled test alone added
false matches at 10,998 intercepts. A single line
would miss points on 10,471 intercepts. The 158
colliding lines gave 222 ideal checks, 217 with
common factors. The additional \(q=3,\ m=1,\ N=12\)
pair \(3+\sqrt{-3},-3+\sqrt{-3}\) checks the
half-integral maximal-order basis absent from
the miniature collisions.

The M4 runs used .67 CPU seconds initially and
.53 CPU seconds, .55 wall seconds and 60,080,128
bytes peak RSS with the planted check. The final
25th-power and scattered-bit bounds took .38 CPU
seconds, .40 wall seconds and 58,769,408 bytes
including imports. All height arguments use small
exponents. The calculations do not supply a batch
answer in the [17,950–20,120 second allowance](quadratic_line_radius.md).
The bounds are unconditional on prime density
and give no direct testing discount.
