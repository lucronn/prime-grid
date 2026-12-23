# Recovering a dense two-square mark with one clipped line per low row

## Protocol · 2026-12-20

Follow up the parallel prime-researcher calculations on the
[dense GRH progression](prime_norm_window_affine.md). Work on
one low-priority M4 thread offline with no prize-sized labels,
predictive confirmation sets, GPU or cloud use. Test a
second way to obtain an aggregate indicator, allowing
ordinary two-square parity to have composite extras.

* Use 16 independent affine blocks of \(n\le2^{22}\) positions
  with no presieve or prior exclusions. Make four binary
  decisions from left-half parity, then ask for one 22-bit
  XOR of the ranks in the chosen block. Allow a zero address
  and a misleading tag. Price a full dense Euler proof and
  independent replay. Test the agent's .50183121 lower bound
  at full width and the proposed crossing at 4,165,619 per
  block, with all selection, composite and digital errors.
  Check each of the 65,536 block parity words and compare
  a shorter eight-block schedule at the same total size.
* With \(D=2^d,\ H=2^\lambda,\ M=D/16\), use signed
  \(a=1\bmod8\), \(b=4v>0\), \(a^2+b^2=N\).
  Fix \(v\bmod M\). Try two Euclidean floor sums and a
  quadratic to remove the whole \(O(H^2)\) high lift
  search. Test exact counts and signed coordinates,
  including negative \(a\), both box edges, empty and
  singleton rows, zero discriminant and lines containing
  more than two **modular** sites. Compare all low rows
  on fixed labels at \((d,\lambda)=(14,1),(15,1),(17,2)\)
  to FLINT divisor counts, and planted or brute-force
  rows to exact lattice enumeration. Seek counterexamples
  to equating the modular count with the integer count.
* Attempt to sum **all** rows by grouping those compatible
  with the same low label. Check the first differing bit
  of the scaled slope, collinearity, forced collisions
  and the rank of the high-word table. Include masks on
  more than one slot and overlapping blocks. Budget one
  bit per surviving row at 320 GB/s. Seek at least
  \(2^{260}\) surviving rows except on probability
  below \(2^{-62}\) when a mask includes a true prime.
  Separate an explicit list or separated table from an
  algorithm evaluating only its parity.

### Signed and rank controls after the first run

The first 12 fixed labels passed the integer count checks
but failed the joint coverage assertion for loose counts,
negative coordinates and long lines. Retain them and add
the first negative-coordinate example from the low row
\(v_0=0\) at each width. Check the identity minor directly
by enumerating a small box with \(d=14,\lambda=1\), two
offsets of step three, and starts with each of four fixed
low anchor values. Count both repeated low hits and rows
having exactly one low-compatible site across both offsets.
Cross-check the resulting high columns against direct
representation counts using all rows.

## Result

Two floor sums count the modular lifts in a row. Prefix
searches and a quadratic then extract its **exact** integer
contribution without a scan through \(2^{175}\) lifts.
An explicit list of the surviving low rows still needs
over \(2^{259}\) bits when an active mask contains a prime,
outside probability below \(2^{-62}\). This cost remains
after cancellation across the masked slots.

With four adaptive parity decisions and one 22-bit tag,
the net floor is **.501831210699** under Dirichlet GRH
if the answers arrive on time. The formulas below account
for false ordinary marks on the unsieved population. The
row algorithm fails the annual acquisition budget.

### One clipped line per row

Retain the [same unsieved labels](prime_norm_window_affine.md)
\(r=166096404,\ \lambda=175,\ d=r-\lambda,\ D=2^d\),
\(g=r+\lambda-3,\ R=2^g,\ H=2^\lambda,\ M=D/16\),
\(X=(DH)^2,\ N=X+D(3+6x)+1\), with \(0\le x<R\).
Every \(N=17\bmod24\) is nonsquare. In each representation
one coordinate is odd, the other a multiple of four.
Since the odd square is one modulo 16, choose its sign
uniquely to give \(a=1\bmod8\), and take the other coordinate
\(b>0\). The count is exactly \(r_2(N)/8\), including all
nonprimitive representations.

For \(0\le v<M\) solve \(4s^2+s+v^2=0\bmod M\) with
\(0\le s<M\). The difference quotient is odd and Newton
doubling determines the unique root. Put
\[
 \alpha=1+8s,\quad Y_0=(4s^2+s+v^2)/M,\quad
 a=\alpha+8Mk,\quad b=4(v+Mj).
\]
Then every represented label in this row satisfies
\[
 \frac{a^2+b^2-1}{D}=
  Y_0+\alpha k+2vj+4Mk^2+Mj^2 .
\]
It suffices to take \(-4H\le k<4H,\ 0\le j<8H\)
because \(|a|,b<2DH\). The low congruence is
\[
 k=C+Tj\bmod M,\quad C=(3+6x-Y_0)/\alpha,\quad
 T=-2v/\alpha\bmod M .
\]
The full wrap on \(x\) disappears because \(M\mid R\).
For \(0\le j<u\) the number of modular points is
\[
 \sum_{j<u}\left(\left\lfloor\frac{C+Tj+4H}{M}\right\rfloor
             -\left\lfloor\frac{C+Tj-4H}{M}\right\rfloor\right).
\]
Each sum uses the [Euclidean floor routine](pell.py).
If positive, invert prefix counts by binary search for
the first one or two sites. There is at most one \(k\)
per \(j\). Every pair of difference vectors of sites
has determinant divisible by \(M\), but its absolute
value is below \(2(8H)^2<M\). Thus the points are collinear.
The congruence restricts their line to a lattice coset.
The first two consecutive ones in the rectangle determine
its full clipped progression, since the box is convex.
Compute the norm on that progression. It is a positive
quadratic and only the integral roots in the clipped range
with \(b>0\) count. A singleton uses direct substitution.
This removes the explicit large-lift enumeration within
a row. It still needs a root and floor calculation per row.

### Many distinct rows survive even for one masked sum

Use independent blocks \(x_{\ell i}=[A_\ell+B_\ell i]_R\)
with uniform starts and odd slopes, at most \(2^{26}\)
positions total and at most \(2^{22}\) per block in the
16-block protocol. Reveal the slopes and the low starts
modulo \(M\). A low hit is a site in the box satisfying
the congruence for one position, before testing the full
label. We bound collisions simultaneously for all masks.

First \(\psi(v)=v/\alpha(v)\bmod M\) is a permutation.
Subtracting the two root equations shows that
\(s(v)-s(w)\) is divisible by the two-part of \(v-w\).
Thus \(\alpha(v)-\alpha(w)\) has three extra factors
of two, up to the modulus. The numerator of
\(\psi(v)-\psi(w)\) after multiplication by the odd
denominators has the same first differing bit as \(v-w\).

Two low hits in a row at the same position imply
\(K+2\psi(v)J=0\bmod M\) for their differences with
\(|K|,|J|<8H,\ J\ne0\). For each \(J\), set
\(e=\gcd(2J,M)<16H\). Only multiples of \(e\) qualify
as \(K\), at most \(16H/e+1\), each with \(e\) solutions
for the row. Thus fewer than \((16H)(32H)=2^{359}\)
rows can have such a collision. Each has \(2^{356}\)
sites and each site permits at most two residues of
\(x\bmod M\). Over the full panel the probability of
seeing a collision of this kind is below \(2^{744}/M\).

For two distinct positions in one block the two sites
require a specific value of \(6(i-i')B_\ell\bmod M\).
The probability over the odd slope is at most \(2^{23}/M\).
One independent start must still pass, costing at most
\(2/M\). Different blocks cost at most \(4/M^2\) for
both sites. Over \(M\) rows, at most \(2^{712}\) site
pairs per row and \(2^{52}\) position pairs, the total
is below \(2^{790}/M\). Since \(M=2^{166096225}\),
these errors are negligible. On the complement every row
has at most one low-compatible pair of site and position
across the entire panel, before any high words are used.

There are \(R/M=2^{351}\) high completions per low \(x\).
Call a class light if it contains fewer than \(2^{260}\)
prime labels. Even without GRH at most \(M2^{260}\)
prime indices belong to light classes, so encountering
**any** such prime costs at most \(2^{-65}\) across the
draw. Otherwise every prime-bearing position has at least
\(2^{260}\) prime completions. Each has one canonical
representation by the sum-of-two-squares theorem. Those
representations occupy distinct low rows by the collision
bound, with no other slot able to cancel them.

For any fixed bit mask including that position, vary the
high part of its block start, keeping all other inputs
fixed. Each of these rows gives a different standard basis
vector in the high-start columns because its one site
defines one full label and hence one start. This gives
an identity minor of order at least \(2^{260}\) over
the binary field. It excludes an explicit scan over the
low survivors and a short separated expansion of the
whole witness table. It leaves the sum after eliminating
the row index open. An equality-only probe chosen from
the revealed low information tests one high word per
site and position. Even \(2^{67}\) adaptive site probes
against all \(2^{26}\) positions have hit probability
at most \(2^{-258}\) by the all-miss path.

### Unsieved mark reliability

For \(N=17\bmod24\) the parity of \(r_2(N)/8\) equals
\(\tau(N)/2\bmod2\). When no inert prime has odd exponent,
the usual product for \(r_2\) differs in the half-count
from the ordinary divisor function by odd factors only.
If any prime three modulo four has odd exponent, there
must be at least two since \(N=1\bmod4\). Both parities
then vanish. A marked composite requires \(N=p f^2\)
with \(p\) prime, \(f\ge5,\ (f,6)=1\).

Let \(\rho\) be the [GRH lower density](prime_norm_window_affine.md)
and \(\rho_+\) the [upper one](prime_norm_window_resolvent.md).
For fixed \(f\le2^{60}\), \(p=N/f^2\) lies in a reduced
class modulo \(6D\) on an interval of length \(6DR/f^2\).
The explicit endpoint errors divided by \(R\) total at
most \(2^{-142}/f\). For larger \(f\) simply sum
\(1/f^2+1/R\) up to \(\sqrt{2X}\). The resulting upper
density of false marks is
\[
 e_f\le\frac{3(\pi^2/9-1)}{(2r-120)\log2}
    +2^{-142}(1+60\log2)+2^{-60}+2^{-171}
    <.096623\rho .
\]
Here \(\sum_{f\ge5,(f,6)=1}f^{-2}=\pi^2/9-1\).
Use \(\rho_+(\rho_++e_f)<1.0966231\rho^2\).

### Four decisions and one rank

On \(b=16\) independent blocks use the odd-mark parity
of the left half to choose left if odd, right otherwise.
Repeat on the chosen half until one block remains. Then
use the XOR of its marked ranks. Each of the 22 bits
is the parity on a fixed bit mask in this block. A zero
tag is a valid address. Accept only a proved prime.

For the probability \(q\) of an odd block, the selected
block is odd exactly if at least one of the disjoint
groups of lengths \(8,4,2,1,1\), in order, has odd parity.
The first odd left half fixes an odd descendant thereafter.
The all-right path ends in the last block. Independence
gives the probability
\[
 H_b(q)=1-\frac{(1-q)(1-(1-2q)^b)}{2bq}.
\]
For \(q=0\) use continuity. Equivalently \(H_b=1-E(1-2q)^J\)
for \(J\) uniform on \(0,\ldots,b-1\) plus a fair independent
bit. Thus \(H_b\) is increasing and concave through \(1/2\)
and \(H_b(q)/q\) decreases there.

Let \(C,F\) count true and false marks in one block.
Credit only odd blocks with a successful tag, with
probability \(T\). Write \(B\) for the probability of
an odd block with a bad tag. Conditional on the parity
pattern, the content of the chosen odd block has the
usual odd-block law. Therefore the success credit is
\(T H_b(T+B)/(T+B)\). This increases with \(T\) and
decreases with \(B\). All odd probabilities are below
\(1/2\) by the first moment at the stated lengths.

Put \(z=n\rho,\ G_1=z-1.0966231z^2,\ B_0=.096623z\).
Let \(\delta=\Pr(F=0,C\ge3\text{ odd})\).
For true singletons with no false marks the polynomial
\(C-C(C-1)-CF\) gives one. It is nonpositive elsewhere,
and at most minus three on the event defining \(\delta\).
The [affine pair bound](quadratic_line_stride.md) therefore
gives \(T\ge G_1+3\delta,\ B\le B_0+\delta\) and
\(\delta\le1.0000001z^2/6\).
We may use the bounds together because their sum is
below \(1/2\). For \(q=G_1+B_0+4\delta\), differentiating
\((G_1+3\delta)H_b(q)/q\) with respect to \(\delta\)
gives at least \(4H_b'(q)-H_b(q)/q\) by concavity.
The replay bounds \(H_{16}'\) from below by 5.3814,
while \(H_{16}(q)/q\le16\). For eight blocks the corresponding
bounds are 2.914 and eight. Thus zero \(\delta\) gives
the conservative floor
\[
      \frac{G_1 H_b(G_1+B_0)}{G_1+B_0}-.002002-2^{-260}.
\]
This charges even arbitrarily misleading multi-hit words.

For \(b=16\) the floor at \(2^{22}\) is .50183121069968.
It is .49999998175735 at 4,165,618 and .50000004583240
at **4,165,619**, or 66,649,904 positions. The factor
\(G_1/(G_1+B_0)\) is above .89 with derivative magnitude
under .12 in \(z\), while \((G_1+B_0)'>.85\). Together
with the bounds for \(H_b'\) this proves monotonicity.
The eight-block control at the same total \(2^{26}\)
only reaches .496842239284. A blind decoder with just
25 answer bits choosing among at most \(2^{25}\) fixed
uniform positions has union bound .437176 even with
free acquisition. This lower limit does not apply to
input-dependent preliminary arithmetic.

If no asked mask includes the eventual prime, all four
decisions must go right and the winning rank must be
zero, since every other position is included in at least
one asked mask on its successful path. The chance the
last block's first label is prime is at most \(\rho_+\).
Consequently the explicit low-row list procedure cannot
obtain a sizable success probability by skipping empty
masks. Computing all low survivors for even one mask
containing a prime exceeds a year at 320 GB/s, including
when the mask is selected after seeing earlier answers.

## Verification and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_gaussian_lifts.py
~~~

The [replay](prime_norm_window_gaussian_lifts.py) matched
56,320 rows on 15 labels with 22 exact sites, 7,411
loose-count discrepancies and 11,261 first-bit comparisons.
The original twelve labels supplied no negative \(a\).
The three added controls supplied eleven. All 52,444
planted lines passed including 396 with more than two
sites. The four small identity minors had sizes 7, 4, 6
and 6, with 326 repeated low rows outside the certified
witnesses. All 65,536 parity words matched the selection
formula, with 63,488 selecting an odd block. Independent
prime-researcher work checked 1,084 root and permutation
values, 244,048 occupied floor counts, 14,688 multiple
progressions, 1,503 two-square counts and the parity and
probability calculations.

Three parent invocations including the coverage failure
and negative-coordinate search used 2.92 CPU seconds,
3.01 summed wall seconds and 169,394,176 bytes peak RSS
on one low-priority M4 thread. Independent work included
.07 timed CPU seconds plus small scalar checks. No
accelerator, cloud, full-size label or predictive data use.

Use 365.25 days, 75 days reserve, 664,386,304 random
bytes in 16 pairs, 80 seconds per pair, 4,660 seconds
per block, .0010003 seconds per raw slot and one CPU
handoff second. With [the two full proof paths](prime_norm_window_affine.md)
at .0066899224 seconds per square, .001 seconds per
addition and the digit cap, 20,074,502 seconds remain
at the crossing or 20,074,042 at full width. This must
cover all root work, accumulation, rejected inputs,
transfers and recovery. The constrained row method fails
this price. No change to the direct estimate or the
December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules) check.
No qualifying prime. Future tests must aggregate the
low rows before materializing the high-word support.

