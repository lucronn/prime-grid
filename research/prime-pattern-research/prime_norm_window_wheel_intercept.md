# How many intercepts can share a supplied energy key?

## Protocol · 2026-12-20

Use the [rank-erased point reader](prime_norm_window_wheel_keyhole.md)
on the fixed ordinary [two-band law](prime_norm_window_wheel_twobands.md).
Fix one contiguous slice of \(m\le100\) bits of the
uniform intercept at arbitrary start \(a\). Allow
every other draw, every other intercept bit, arbitrary
preparation independent of the slice and adaptive
exact match-or-empty queries over all 16 panels.
Recover a first signed site, counting even a failed
primality test as success for this upper bound.
Retain both signs and arbitrary multiplicities.

1. Strengthen the universal \(4\cdot2^{23}\) bound
   on completions per vertical key to **64**, with
   no exceptions on the allowed law. For one vertical
   preimage and panel use \(x=x_*+Bz\). At low starts
   try collinearity in \(z,g i+q2^a u\), using
   \(qw=2hR+g\) and the hidden integer \(u\).
   At high starts try \(z,i\) alone and use the
   squarefree wheel to limit the slope. Bridge the
   two ranges with the prime-researcher's mixed
   determinant identity on a pair of the same sign.
   Test exact signs, valuation bounds, endpoints,
   empty or repeated ranks, and try removing the
   same-sign constraint when estimating real spans.
2. Strengthen further to **one** simultaneous match
   per vertical key over the entire observation
   outside probability \(1.11\cdot10^{-10}\). Test the
   prime-researcher's short-denominator controls on
   all separations of a toy distribution. Use high
   or low spacing to exclude coincident levels, then
   the integer difference counts from the translated
   keys, paying for all completions. Include the case
   of a repeated vertical coordinate. Check simultaneous
   versus per-probe failure, adaptive negative paths,
   multiple observations and the danger of treating
   almost-sure uniqueness as a worst-case guarantee.
3. For the actual annual bit budget at 320 decimal
   GB/s and the residual after all fixed costs,
   find the least integral width giving an upper
   bound below .50 in each model. Require 74 bits
   in the universal case and 68 on the actual draw
   at the whole-year budget. Check one bit less and
   the fully observed control. Count all setup, proof,
   replay, seed, candidates and execution assumptions
   on the original law. Avoid extrapolating to a
   fully informed search. Use symbolic exponents and
   small exact grids, one low-priority M4 thread, no
   production inputs, fitting, holdouts, GPU or cloud.

### Arbitrary hidden positions before measurement

Independently the prime-researcher and the parent
obtained the same strengthening. For any mask of
at most 2,500,000 hidden bits, some block of 64
successive bits between positions 90 and
\(\log_2 R-1\) is untouched. Multiplication by the
short prime \(q\) cannot bridge that gap except by
exact equality of the low pieces. Test whether a
coincidence forces equality of the short numerators
modulo \(q\), **simultaneously for every such mask**.
Sum the remaining integer-difference exceptions over
all masks with the cruder \(2^{28m}\) factor and
charge the visible-word atom. Use the paths with all
responses empty to allow the proposer to choose both
intercept bits to read and queries adaptively.

Check the gap argument exhaustively for small prime
denominators, all signed sparse differences in small
bit sets, repeated ranks, legal and illegal gap
lengths, and a deliberate equal-numerator collision.
Check the adaptive partition by enumeration and an
adversarial oracle that leaks a bit on misses. Audit
the physical inequalities by integer powers, including
the middle sign span and two determinant identities,
the entire range of starts and the two calendar prices.

## Result

A whole-draw vertical key can cover at most **64**
completions of a fixed contiguous slice of at most
100 bits. This holds at every permitted setting of
the visible inputs. On the actual random draw,
simultaneously for every mask of at most **2,500,000
arbitrary bit positions**, each key covers at most
one site across all completions except on an event
of probability below \(1.11\cdot10^{-10}\).

Consequently a proposer still missing any **68
intercept bits** has chance below **.273719** of a
first site, even if it chooses which bits to read
adaptively and gets one exact whole-draw query per
bit at 320 GB/s for a year. It can use the rest of
the candidate description freely. This prices a
restricted point-query strategy. Reading all the
input is itself inexpensive. The obstacle is how to
combine it to find a key.

### Draw and vertical key

Keep the [ordinary draw](prime_norm_window_wheel_twobands.md).
Use
\[
 r=166096404,\quad b=110730962,\quad
 t=r+1-b=55365443,\quad s=19,\quad
 B=2^b,\quad S=2^s,\quad R=2^{r+128},\quad V=2^{r+240}.
\]
The fixed wheel \(P\) is squarefree, coprime to 6,
with \(2^{48402916}<P<2^{48402918}\). For the shared
prime \(2^{61}<q<2^{62}\), write
\[
  q a_j=R h_j+c_j,\qquad qw=2hR+g,\quad
 0<c_j<2q,\quad q<g<5q .
\]
Here \(g,w\) are odd, \(1\le h,h_j<q\), and
\(R/q<w<2R\). The rotation and
[rank-erased key](prime_norm_window_wheel_keyhole.md)
give at most two possible signed vertical coordinates
\(y\) independent of the uniform intercept \(v<V\).
For each such \(y\) and panel \(j\), seek
\[
 F(x)+G(y)=C+27BP(v+a_j+wi),\qquad
 F(x)=36x^2+21x,\quad G(y)=2y^2+y,\quad 0\le i<S .     \tag{1}
\]
Both coordinates are in \([-2^r,2^r)\).
The proposer specifies a vertical energy key. A
reply gives all matching sites on the 16 panels,
or a single empty result. The first positive reply
ends the experiment. This generous success event
even includes ordinary composites.

### A uniform two solutions per vertical coordinate and panel

Let \(v=v_0+2^a u\) with \(0\le u<2^m,\ m\le100\).
Fix \(y,j\) and all visible data. The odd difference
quotient of \(F\) forces \(x=x_*+Bz\) with a unique
\(x_*\bmod B\). Thus \(|\Delta z|<2^t\) and
\[
 Q(z)=36Bz^2+D z+E=27P(wi+2^a u),\qquad D=72x_*+21.   \tag{2}
\]
Distinct solutions have distinct \(z\). Indeed for
\(a\ge s\) the low bits distinguish ranks in
\(wi+2^a u\), and below \(s\) the slope exceeds
the entire hidden range. For \(a\ge56000000\)
two solutions with equal \(i\) have the same \(z\)
by (2) modulo \(2^{\min(a,b)}\). For \(a<56000000\),
two solutions of one sign with the same rank are
impossible by the
[fixed-rank spacing argument](prime_norm_window_wheel_keyhole.md).

Suppose there are three solutions. For each variable
write \(z_{ij}=z_i-z_j\) and
\([z,l]=z_{12}l_{13}-z_{13}l_{12}\), where subscripts
now enumerate the solutions. The useful exact identity is
\[
 [Q(z),l]=(D+36B(z_2+z_3))[z,l]
                +36Bz_{12}z_{13}l_{23}.                 \tag{3}
\]
Introduce \(J=g i+q2^a u\). Since
\(q Q(z)=27P(J+2hR i)\),
\[
          B\mid[z,J],\qquad 2^{\min(a,b)}\mid[z,i].
\]

**Low starts, \(a\le54000000\).** We have
\(|J_{ij}|<2^{a+165}\), so \(|[z,J]|<B\) and it
vanishes. Equal \(J\)'s force equal \(z\bmod B\),
hence equal \(z\), which is impossible. For \(a>s\)
and distinct ranks,
\(\nu_2(J_{ij})=\nu_2(i_{ij})\le18\). An equal-rank
pair must have opposite signs, and its difference
\(J_{ij}\) has valuation at most \(a+99\).
For \(a\le s\), all nonzero
\(J\)-differences have valuation below 186 by size.
Thus in the low range \(\nu_2(z_{ij})=\nu_2(J_{ij})\)
by (2) after multiplication by \(q\), as each
valuation is below \(b\). At most one pair can have
equal rank. For \(a>s\) the sum of the three
valuations is at most \(54000000+99+36\).
Applying (3) with \(l=J\) gives
\[
          36qBz_{12}z_{13}J_{23}=27P(2h)R[i,J].
\]
The left side is nonzero and has valuation at most
\(b+2+\max(3\cdot186,54000000+135)<r+128\).
The right side is divisible by \(R\), a contradiction.

**High starts, \(a\ge56000000\).** All ranks are
distinct. Here \(|[z,i]|<2^{t+s+1}\), forcing zero.
By (2) the \(z\)-differences have the valuations
of the corresponding rank differences, at most 18.
Equation (3) becomes
\[
              36Bz_{12}z_{13}i_{23}=27P2^a[u,i].        \tag{4}
\]
Thus \(a\le b+56\). Write the common slope as \(c/d\)
in lowest terms. Multiplying by \(d^2\) gives
\(P\mid c^2 i_{12}i_{13}i_{23}\). Squarefreeness
gives \(|c|\ge P/S^3\), and each nonzero \(z\)
difference is a multiple of \(c\). The left side of
(4) is at least \(36BP^2/S^6\), whereas the right
is at most \(54PB2^{56+100}S\). This is impossible.

**Middle starts.** Take \(54000000<a<56000000\).
Order solutions so that the first two have the
same sign of \(x\), with zero on the nonnegative
side. Their ranks differ. Then
\[
                     2^{48000000}<|z_{12}|<2^{52000000}.
\]
For the lower bound divide the energy gap, at least
\(27BP(w-2^{a+100})\), by \(B|36(x_1+x_2)+21|\),
using \(w>R/q\) and denominator at most \(B2^{r+7}\).
For the upper bound use
\(15(x_1-x_2)^2\le |F(x_1)-F(x_2)|\)
on one sign, with upper gap \(27BP(2RS+2^{a+100})\).
The same bound on opposite signs can fail.

Write \([z,i]=2^a k\), so \(|k|<2^{1366000}\).
The prime-researcher's determinant elimination uses
\[
 2^{b-a}\mid gk+q[z,u],\qquad
 i_{12}[z,u]=z_{12}[i,u]+u_{12}[z,i].
\]
Consequently \(gki_{12}+qz_{12}[i,u]\) vanishes
modulo \(2^{\min(a,b-a)}\). The latter exponent
exceeds 54 million. The magnitude of the sum is
smaller than this modulus since \(|[i,u]|<2^{120}\).
It vanishes over the integers. The first term has
magnitude below \(2^{48000000}\), and the second
would exceed that if nonzero. Thus \([i,u]=k=0\).
Equation (4) is impossible since \([z,i]=0\)
and distinct \(z\)'s and \(i_1\ne i_2\) force
\(i_{23}\ne0\).

Each of the two possible \(y\)'s therefore allows
at most two solutions per panel over the **entire**
rank range. This gives \(2\cdot2\cdot16=64\)
completions even in the worst case.

### Simultaneous isolation on the actual draw

Here the hidden positions can be scattered. Fix an
arbitrary set of \(M=2500000\) positions and vary
all its bits, keeping the remaining bits of \(v\)
visible. Every smaller ambiguity is included in some
such set. Two completions have difference \(z\)
equal to a signed sum of powers at the chosen
positions. Among the disjoint 64-bit blocks in
\([90,\log_2 R)\) at least one is untouched since
\(\lfloor(\log_2 R-90)/64\rfloor>M\). If this
block starts at \(l\), then
\(z=z_0+2^{l+64}z_1,\ |z_0|<2^l\). This uses the
difference of the two words before propagating any
borrows.

If levels coincide across completions and positions,
for some panel pair \(j,k\) and rank difference \(d\),
\[
    qz+R(h_j-h_k+2hd)+E=0,\qquad
    E=c_j-c_k+gd,\quad |E|<2^{85}.
\]
Thus \(qz_0+E=0\bmod2^{l+64}\), and the magnitude
bound forces exact zero. It follows that
\(h_j-h_k+2hd=0\bmod q\). This condition has lost
all dependence on the mask. In one panel it forces
\(d=0,\ z=0\). On distinct panels one numerator
is fixed modulo \(q\) after conditioning on the
others. The maximum atom is \(2/(q+1)<2^{-60}\).
Hence **simultaneously** across all choices of the
hidden bits the probability of a repeated level is
at most \(120(2S-1)2^{-60}<1.1\cdot10^{-10}\).
The same argument was obtained independently by
the prime-researcher.

Fix good short draws. For one mask clear its bits
in the uniform \(v\) to get a visible word \(v_0\)
of maximum atom \(2^M/V\). There are at most
\(2^{23+M}\) choices of panel, rank and completion.
Apply the [integer collision count](prime_norm_window_wheel_keyhole.md)
to the exact vertical key, with \(K=K_{-2}\).
If different \(y\)'s share a key the nonzero energy
difference has at most \(2^{90}\) choices by the
same bound, and at most \(2^{23000001}\) ordered
coordinate pairs per difference. A fixed \(y\) gives
at most \(2^t\) possible \(x\)'s by reduction modulo
\(B\). A position and completion then fix \(v_0\).
For the same \(y\) on two distinct levels choose both
positions and completions first. Subtraction in (1)
gives a fixed nonzero horizontal difference, so use
the same divisor bound and at most \(2^t\) possible
vertical lifts. At one level the same \(y\) forces
the same site.

There are fewer than \(2^{28M}\) masks since
\(\log_2 V<2^{28}\). The total probability of a
collision of distinct sites with equal keys, outside
the repeated-level event, is therefore below
\[
      \frac{2^{23000000+2(23+M)+t+8+M+28M}}{V}
                 < 2^{-10000000}.
\]
This counts bad **visible words**, including ones
whose actual hidden values give no site. Combining
both exceptions and the seed failures costs less
than \(1.11\cdot10^{-10}\). This part uses the
ordinary input distribution and elementary integer
bounds, without a prime-density or GRH hypothesis.

### Adaptive proposals and costs

Fix the independent advice, random coins and other
inputs. Run the proposal mechanism on a path with
every query answered empty. Stop after \(C\) queries
or just before a bit read that would leave fewer
than \(m\) unread bits. Until the first positive
answer this path agrees with the real one. Its
terminal transcripts partition the uniform inputs
into subcubes. Every unrevealed bit remains free
since guesses and bit addresses depend only on
earlier revealed data and the stipulated replies.

Subdivide each terminal cube by fixing all but \(m\)
of its unread bits. All queries on the path are fixed.
For \(m\le M\), off the simultaneous exceptions at
most \(C\) of the \(2^m\) completions yield a first
hit. Equivalently, a subcube having any collision
is already included in the charged exceptional
observations. Summing over subcubes gives an upper
bound \(C/2^m+1.11\cdot10^{-10}\). In the universal
contiguous case, require an unread contiguous block
of \(m\le100\) on each terminal path. Then the bound
is \(64C/2^m\) with zero exceptions. A negative
answer revealing other information or an aggregate
test of many keys changes the observation model.

One query per transferred bit grants
80,787,456,000,000,000,000 queries in a Julian year.
The original wheel through \(2^{25}\), no prior
exclusions, 16 panels and over \(2^{166096620}\)
prime lifts per slot conditional on GRH persist.
Charge the 20,793,859-byte seed, 75 reserve days,
9,400 assumed setup seconds, .0010003 seconds for
each slot, and 4,981,829.14 projected T4 seconds
plus one CPU second for proof and independent replay.
The residual 20,077,978.73 seconds must cover all
actual preparation, reads and remaining costs.
Use the [unrounded residual](prime_norm_window_wheel_caps.md)
in the following comparison. Each entry gives the
first hidden width where that bound falls below .50.

| Reader information | Full year, bits | Residual, bits |
|---|---:|---:|
| Fixed-rank spacing only, contiguous | 93 | 92 |
| Uniform panel bound, contiguous | 74 | 73 |
| Simultaneous isolation, scattered | 68 | 67 |

The upper bounds at the reported widths are below
.273719 for a full year and .348298 for the residual.
One bit less gives bounds above .54743 and .69659,
respectively. These upper bounds for finding any site
do not price finding a prime with full information.
The setup and annual savings credited here are zero.

### Checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_intercept.py
~~~

The [replay](prime_norm_window_wheel_intercept.py)
verified 2,400 quadratic identities including 2,212
noncollinear cases and 1,080 middle congruences.
All 38 opposite-sign controls broke the real bound.
Among 168,448 short offsets the 27,134 qualifying
sparse representations passed. A shorter gap failed
54 times. The adaptive control checked 972 terminal
cells including 18 deliberate collisions. Leaking
one bit on a miss permitted three successful inputs
in four with just two queries. The second run added
the explicit allowance for one equal-rank pair of
opposite signs in the low range. Two low-priority
M4 runs used .20 CPU and .24 summed wall seconds,
peak RSS 21,217,280 bytes. No production inputs,
fitted data, GPU or Colab.

The next experiment should exploit the full intercept
inside a single joint search. Test whether a union
of rank columns can be certified empty by a short
calculation on its endpoints, and charge every
unsuccessful refinement against the
[ordinary prefix budget](prime_norm_window_wheel_caps.md).
