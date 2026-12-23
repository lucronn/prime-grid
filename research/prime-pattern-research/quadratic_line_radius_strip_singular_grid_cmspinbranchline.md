# A positive branching tree and an exact jump over every nonturn

## Protocol · 2026-12-19

Test whether the [four-state lift](quadratic_line_radius_strip_singular_grid_cmspinwordlift.md)
can be replaced by a recursion on just the odd signed
vertices. Use the shell \(de+z^2=8\cdot4^k\), \(d=1,e=7\bmod8\),
\(z=1\bmod4\), \(d,e>0\). From each vertex use both
\(s=z,-z\). Try the two children
\[
   (d,4e+4s-d,2s-d),\qquad (4d-4s-e,e,2s+e)
\]
when positive. Predict unique descent, two children away
from a turn and at most two extra children at turns.
Classify the **new** vertex as a turn when
\((d'+e')^2<4(8\cdot4^{k+1})\). Check all four emission
types and the effect of deleting the extra children.
Check whether every path avoiding new turns is a complete
binary tree with one fixed norm after the first step.

For a fixed nonturn and a gap of \(t\) levels, predict
one descendant per signed address of depth \(t\), with
one of the two real signs determined by that address.
Try to compute this section directly and recover the
primitive, alternate coprime and ordinary sums, keeping
the selector at five and repeated factors. Test the
number of additional turn roots per level, their
contribution, and which subtrees survive the actual
trial filtering. Price the number of jumps in an
explicit implementation. Reject exact identities at
a single discrepancy. Include controls treating turn
parents as fixed-norm nodes and dropping the gcd.

Check small complete shells through \(k=6\), then
\(7,\ldots,11\). Use direct divisors, the greedy
Farey traversal and the independent spin labels.
Use actual log residues and both signs for the
signed tests. Include partial-address jumps and
full-depth injectivity checks. The initial unrestricted
four-way sign pilot in the two odd top coordinates
showed collisions already after two steps when changing
the inherited norm. Its role is to motivate the fixed-norm
condition. Use tiny inputs and low priority throughout.

### Additional production-scale control

After the small tree checks, use sparse arithmetic to test
one positive and one negative case on a single long segment
at each real width and lag. Use height 64 and fixed second
norm \(h=2^{61}-1\), with \(\sqrt2=2^{31}\bmod h\).
Construct a start forcing the central label to contain
\(h\) exactly once, another with at least two copies, and
a nearby start expected to miss the segment. Check using the
direct shell modulo \(h^2\), selection at five and the
[physical progression](quadratic_line_radius_strip_singular_grid_cmlength.md).
These are planted arithmetic controls, excluded from any
yield estimate. No full candidate, random search or sieve.

## Four formulas with a unique parent

Put \(M_k=8\cdot4^k,\ R_k=\sqrt{M_k}\). Use all triples
\[
     de+z^2=M_k,\qquad d,e>0,\quad
     d=1,\ e=7\bmod8,\quad z=1\bmod4 .
\]
These are exactly the [signed real records](quadratic_line_radius_strip_singular_grid_cmspinwordlift.md).
At \(k=0\) the only triple is \((1,7,1)\). For each
old triple and each \(s\in\{z,-z\}\), retain the positive
children
\[
 A_s=(d,4e+4s-d,2s-d),\qquad
 B_s=(4d-4s-e,e,2s+e).                                      \tag{1}
\]
No ordering of the old word or residual matrix is needed.
The new norms have the required residues since \(d,e,s\)
are odd, and each squared label plus norm product is \(4M_k\).

Given a new triple \((a,b,w)\), if \(b-a>2w\) the old
triple before signing is
\((a,(b-a-2w)/4,(w+a)/2)\). Otherwise it is
\(((a-b+2w)/4,b,(w-b)/2)\). Equality would make
\(4M_k=(w+a)^2\). In the first case \(w+a=2\bmod4\),
in the second \(w-b=2\bmod4\); the recovered label
is odd. The equation at \(M_k\) then gives the required
classes of both positive norms. Choose the old sign one
modulo four. This proves unique descent and exhausts the
next level. An [independent calculation](quadratic_line_radius_strip_singular_grid_cmspinedgesum.md)
also verified the inverse.

### Two mandatory children, plus turns

Call a vertex a turn if its incoming and outgoing Farey
letters differ. Equivalently
\[
            |d-e|<2|z|,\qquad\text{or}\qquad d+e<2R_k.       \tag{2}
\]
Indeed the next letter depends on the sign of \(d-e-2z\),
and the previous one on \(d-e+2z\) by reflection.
Equality in either comparison would make \(M_k\) a square.

For fixed \(s\), let \(v=(R_k+s)/d,\ u=(R_k-s)/d\).
Both are positive and \(uv=e/d\). The child \(A_s\)
exists just when \(v>1/2\), and \(B_s\) just when \(v<2\).
Their respective new endpoint ratios
\(((2R_k-w)/a,(2R_k+w)/a)\) are
\[
    (2u+1,2v-1),\qquad
    \left(\frac{u}{u+2},\frac{v}{2-v}\right).                 \tag{3}
\]
The turn condition is that the two ratios straddle one.
Thus for **each sign** exactly one child is a nonturn.
Use \(A_s\) when \(v>1\), and \(B_s\) when \(v<1\).
Any extra child is a turn. These are respectively the
pure and mixed emissions in the word lift.

If the old vertex is a nonturn, changing \(s\) interchanges
two ratios on the same side of one. Its two nonturn children
keep the same smaller norm \(h=\min(d,e)\) and remain on
that same side. At a turn one child keeps \(d\), the other
keeps \(e\). Thus there is a disjoint decomposition of a
complete level \(K\) into

* the nonturn descendants of \((1,7,1)\),
* the nonturn descendants of the two nonturn children of
  **each** turn at an earlier level, and
* the turns at the final level.

Here every descent in a listed subtree avoids any further
turns. Each record has a unique last turn or none. In
particular if \(T_k\) is the number of turns at level \(k\),
the full number of signed records at \(K\) is
\(2^K+\sum_{k=1}^K 2^{K-k}T_k\).

## An exact jump through \(t\) levels

Take a nonturn source \((d,e,z)\) at level \(k\).
Write \(h=\min(d,e),\ g=\max(d,e),\ t=K-k\ge1,\ B=2^t\).
All \(B\) descendants with no further turns are given by
\[
       w=\epsilon Bz+b h,\qquad \epsilon=\pm1,\quad
       -B<b<B,\qquad w=1\bmod4.                               \tag{4}
\]
For \(t=1\) use (1). At a later step \(w\) becomes
\(\pm2w-h\) if \(h=d\), or \(\pm2w+h\) if \(h=e\).
This preserves (4) with twice the bound. For each sign
the allowed \(b\)'s have a single class modulo four,
so there are exactly \(B\) choices altogether.
Modulo \(4B\) they are all distinct. For equal signs this
follows immediately from the range and odd \(h\). For
opposite signs a collision would require a difference
of \(2B\bmod4B\) between two \(b\)'s, also impossible.
The two distinct children of each parent and unique descent
therefore prove (4) at every level.

Consequently **every** address \(w_0=1\bmod4\) at log depth
\(m\) has \(2^{t-m}\) raw records in this subtree if
\(m\le t\), and at most one if \(m>t\). This property
precedes selection, trial sieving and common-factor weights.
It fails for a general pair of children of a turn when
treated as if they had the same fixed norm.

### Direct index for deep addresses

For \(m\ge t\), write \(L=2^{m+2},\ A=L/B,\ c=\lfloor w_0/B\rfloor\).
For each sign, solve **once** for an index \(i\):
\[
 \epsilon z-h\le c+Ai<\epsilon z+h,\qquad
 i=(\epsilon Bz-w_0)L^{-1}\bmod h .                             \tag{5}
\]
Then \(w=w_0+iL\). The interval follows exactly since \(w_0\)
is odd and \(0<w_0/B-c<1\). The mod-\(h\) condition makes
\(b\) integral. Test the first index in that class above
the lower endpoint. By (4) at most one sign and index
can succeed. The only input from \(w_0\) required for (5)
is \(c\) and \(w_0\bmod h\). The width of the input to the
floor calculation can thus be much smaller than \(K\)
on a sparse start. A positive record still needs its weight.

### All shorter addresses and exact weights

Equivalently take
\(b=(w_0-\epsilon Bz)h^{-1}\bmod L\) in the open interval
of (4), for any \(m\). The variable norm is
\[
   g'=B^2g-2\epsilon B z b-hb^2,\qquad
   \gcd(h,g')=\gcd\big(h,b-\epsilon B g/(2z)\big).              \tag{6}
\]
The division denotes reduction modulo \(h\), since
\(\gcd(h,z)=1\). Selection at five leaves three classes
in the progression, each stepping by \(5L\). For each
squarefree \(q\mid h\), a single position class modulo
\(q\) within each progression satisfies \(q\mid g'\).
If the progression has length \(n\) and first such offset
\(0\le r<q\), its count is \(\lfloor(n+q-1-r)/q\rfloor\).
Weight these counts by \(\chi(h)\mu(q)\chi(q)\) for
the [primitive sum](quadratic_line_radius_strip_singular_grid_cmspindivstrip.md),
or \(\chi(h)\mu(q)\) for the
[coprime sum](quadratic_line_radius_strip_singular_grid_cmspinprimjoin.md).
For the ordinary count use \(q=1\) only. This costs up
to six short progression counts per squarefree divisor
of \(h\), plus obtaining that support. For the parity
of a singleton in (5) only selection and one gcd are
needed, directly from (6) or the label modulo \(h^2\).
Subtracting the two child totals gives the required
signed difference. The arithmetic effort to find the
sources is considered below.

### A restriction from trial survival

On the [actual signed windows](quadratic_line_radius_strip_singular_grid_cmlength.md)
at \(K=166490646\), one can use the
[trial-filtered parity](quadratic_line_radius_strip_singular_grid_cmspintrialjoin.md)
and restore the filter on the final labels. If \(h>1\)
survives a cutoff \(2^f\), then \(2^f<h<R_k<2^{k+2}\).
So the nonturn source must have \(k\ge f-1\).
At \(m\ge K-25\) it follows that \(m-t\ge f-26\).
Thus all surviving subtrees with \(h>1\) use the
at-most-one case of (5) with at least 14 surplus digits
at TF40, or 16 at TF42. Among **all** dyadic addresses
at depth \(m\) such a subtree occupies at most a fraction
\(2^{26-f}\). The scheduled starts are a special subset
of addresses. This fraction is not a probability for
the scheduled starts. The \(h=1\) records are immediate
from \(d=1,e=N\) when nonturn. The hard contribution is
from other divisors, including final turns.

## Cost of obtaining the sources

For a turn of first norm \(d\), (2) gives
\(d<2R_k\) and \(|R_k-d|<|z|<R_k\).
At each root modulo \(d\) this interval has length at most
\(d\) and supplies at most one positive magnitude.
Choose its signed representative. Thus a turn census
uses at most \(\sum_{d<2R_k,\ {\rm active}}2^{\omega(d)}
\le 2R_k\) candidate roots by the
[active-root bound](quadratic_line_radius_strip_singular_grid_cmspindivstrip.md).
Across all levels the number of individual sources and
terminal turns to check is \(O(2^K)\). This is a count
of indices, excluding arithmetic, generation and support
costs. It can avoid reading the complete word.

### A lower bound even on the last two layers

There are more than **\(2^{K-13}\)** distinct turns across
levels \(K-1,K\) at the target height, before filtering
the address, five or the gcd. To see it put \(F=2^{K/2}\)
and \(R=R_{K-2}=F^2/\sqrt2\). Choose
\[
 11F/16\le x<3F/4,\quad 0<y\le F/64,\quad x\text{ odd},
 \quad y\text{ even},\quad \gcd(x,y)=1 .
\]
Of the \(F^2/4096\) points before the gcd, the fraction
lost is bounded by
\(\sum_{p\ {\rm odd},\ p\le F/64}(1/p+32/F)/p<1/2\),
using \(1/9+1/6\) for the reciprocal squares and the
harmonic bound for the rest. Then
\(d=x^2-2y^2=1\bmod8\) lies strictly between \(2R/3\)
and \(4R/5\). The [generator cone](quadratic_line_radius_strip_singular_grid_cmspinrootgap.md)
ensures distinct pairs of opposite roots for the same
\(d\), since \(0<y<x/2\).

For each of the opposite roots of \(z^2=R^2\bmod d\)
from this generator, take the largest integer \(z<R\)
in its class, with deficit \(\delta=R-z\) in \((0,d)\).
On doubling the radius and root, the new largest integer
is \(2z\) or \(2z+d\). The latter occurs precisely for
\(\delta>d/2\) and is odd. If neither of the next two
levels supplies an odd largest integer for this root,
then \(\delta<d/4\). This cannot happen for both roots.
The sum of their deficits is \(2R\) modulo \(d\),
and \(5/2<2R/d<3\) gives a remainder larger than \(d/2\).
Thus some doubled level gives an odd integer in the
top interval of length \(d\), necessarily a turn. Changing
its sign to one modulo four preserves the turn. Distinct
opposite root pairs stay distinct since two is a unit.
This rules out a direct source list. A method finding
only occupied sources could avoid it.

## Replay and sparse endpoint tests

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinbranchline.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinbranchline.py)
matched 14,983 signed vertices, including 1,009 turns, to
trial divisors and the independent word lift. It matched
4,094 spin words and 8,177 signed parent counts. Deleting
the new turns changed 490 label parities and dropping
the gcd changed 104. Assigning only the smaller norm
to both pure children of a turn failed at all 1,009.
The jump partition reproduced 13,974 nonturn endpoints.
There were 3,039 address comparisons including 128 selected
overlaps, 2,026 direct index checks and 3,631 distinct
turns forced by the last-two-level construction at small
even heights.

At the actual \(K\) the test jumps **166,490,582** levels
from a nonturn at height 64 with \(h=2^{61}-1\).
The Lucas–Lehmer check verifies this prime. Since
\(2^{31}\) squares to two modulo \(h\), lift the root
once to \(h^2\) and solve for the affine start \(v\)
making \(w_0=2^{K+1}\sqrt2\bmod h^2\). Shifting \(v\)
by \(h\) leaves a single copy of the prime. The resulting
24 tests at both widths and all three lags supplied six
double hits, six single hits, nine misses and three shifted
hits. These are prescribed divisibility checks, not
prime-search samples.

The nearby start \(v+1\) had been expected to miss.
At \(W=1180672\) its hit moves to index
\(-90\cdot2^{(a-W)\bmod61}\), giving \(-2880,-1440,-720\)
at lags \(22,21,20\). The congruence follows by dividing
the shift in \(w_0\) by the index stride modulo \(h\).
All three indices still pass five. A further shift
\(2^{30}\) missed at both widths. The checks use short
residues and the high part of the start only. The initial
implementation corrected the factor two in the lifted
root residual and isolated an invalid fixed-norm control.
Including those attempts, the unrestricted pilot and the
offset check, the runs used **1.47 M4 CPU seconds**, 1.58
summed wall and 39,780,352 bytes peak RSS. No full-size
power, production sieve, GPU, cloud or training.

## Independent extension to occupied signed contributions

Independent review verified the jump, the box construction
and the sparse controls. It also gives a bound **after**
addressing, selection and the gcd, before any trial mask.
Set \(j=K-W,\ r=W-12\) at either width. Apply the top
two-layer construction with even height \(r\) instead of
\(K\), so now \(F=2^{r/2}\). Discard nonprimitive points and
those with \(\omega(d)\ge40\). The first loss is below
.279 of the box. Each norm has at most \(2^{\omega(d)}\)
generators. The active second moment used in the
[local isolation proof](quadratic_line_radius_strip_singular_grid_cmspinrootgap.md)
therefore bounds the second loss by
\(2^{r-40}(1+\log(2^r)/4)<2^{r-21}\).
More than half the original box survives, giving more than
\(2^{r-13}=2^{W-25}\) distinct turns at \(k=r-1,r\).

Keep each such turn's nonturn child inheriting \(d\).
Its gap to the final height is \(t=K-k-1\). For either
child address at depth \(j\) and either sign in (4) there
are exactly \(2^{t-j-1}\ge2^{10}\) raw hits. Each of three
selected classes at five has length at least
\(\lfloor2^{10}/5\rfloor=204\). The reciprocal sum of the
first 64 active primes is below .552 by the same isolation
proof. By (6) more than \(.448\cdot204-39>52\) hits
per class are coprime. Thus each retained source has more
than \(2^9\) coprime hits at the parent of level \(j\),
counting both signs and both children.

Factor out the common character \(\chi(d)\) of each
source. For the coprime histogram \(U\) its nonnegative
count \(n_0\) at this parent is at most \(2^{13}\).
The [telescope and cap argument](quadratic_line_radius_strip_singular_grid_cmspinrootgap.md)
along **any** 14 requested digits beginning at \(j\)
gives a sum of absolute normalized differences at least
\(n_0/2^{W+1}>2^{8-W}\) per source, by integrality of
the terminal count. Capping each source-step at \(2^{8-W}\)
preserves this lower bound in total. Thus across all
sources the capped mass exceeds \(2^{-17}\). Even allowing
\(2^{-52}\) termwise absolute error per level, some level
requires more than **\(2^{W-30}\)** distinct source
contributions. For the primitive \(R\), replace the upper
bound for \(n_0\) by \(2^{52}\) and the number of
steps by \(53\). The accumulated debit
is below \(2^{-46}\), giving more than **\(2^{W-32}\)**
sources on some level. This rules out independent source
evaluation at these levels. It allows cancellation between
sources, the restoration of a trial mask on final parities
and the local decoder that avoids the indicated levels.
