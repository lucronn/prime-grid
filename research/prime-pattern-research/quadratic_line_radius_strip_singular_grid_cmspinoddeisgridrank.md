# A binary cut of the complete weighted wheel calculation

## Protocol · 2026-12-19

Ask whether the full summed output admits a small exact
linear state on reading first the low \(d\) bits of each
of the two start coordinates, then both high parts. Use
the [ordinary word](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md) with the
[681-draw law](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md), including
the real cuts, selector at three, quadratic shifts,
all ranks and the capacity test. Also test the reflected
version. Seek a conditional rank above \(2^{120}\)
for the actual output, using only the same Dirichlet
GRH and the proved first and second moment estimates.
This is a test of exact linear separation. It cannot
price unrestricted computation or a decoder allowed
to err on some starts.

Use a 180-bit cube. Pair two different positions of
one row at each split prime \(p\ne7\bmod24\) between
\(2^{23}\) and \(2^{27}\). Use one prime per pair and
bit. Try a common linear code of minimum distance eight
to control missed lifts by averaging instead of fixing
the full square modulus. Bound the concentration of
the low residues directly from second differences of
the oriented dyadic root. Check all constants against
the existing 256-slice counts. Reject the construction
if the prime supply, widths, diagonal density or bad
pair budget fails.

For finite controls, enumerate the projected primes
by three compact residue sieves and compare to ordinary
trial sieving up to \(2^{16}\). At depths 6 through 11
check the low-root second difference including saturation
for all step pairs at a fixed origin, and on all triples
through depth 7. Compare collision counts for odd
moduli 3, 5, 7, 15, 17 and 31. For the code check the
small restriction through 16 points and exhibit the
effect of omitting the fifth moment. On small split
primes check the paired roots, exchanged diagonals,
the one further lift and the failures from forcing
only divisibility. Include \(p=7\bmod24\) as a control.
Check complete tiny signed grids against the ordinary
positive-pair count and a crossed matrix against direct
field elimination. Reject an identity on one discrepancy.
One local low-priority process. No target-sized powers
or new fitted ranking.

### Correction to the negative control

The first run passed the supply, width, loss and root
checks, then stopped at the shortened code. On the
first 16 points, both distances were eight. Keep that
comparison. At 180 points there are more triples than
possible first and third power sums. Find two different
triples with the same sums, check their symmetric
difference has weight six and verify that the fifth
sums differ. The original small sample did not force
this collision.

## Result and the cut

Assume Dirichlet GRH as in the [wheel count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md).
Write
\[
 K=166490646,\quad d=111490646,\quad D=2^d,\quad L=D/2,
 \quad q=2^{14},\quad T'=M2^{K-47693}.
\]
The wheel \(M\) is unchanged. Set \(R'=T'/q,\ C'=3T'/8\).
Use the actual signed runs, with \(x=x_0+R'i,\ y=y_0+C'j\)
and \(N=2y^2-x^2\). The answer is the sum of
\(a^{\rm rank}\) over odd marks in the field of size
\(2^{48}\), where all real positions receive ranks,
even the zeros at three. Let one of the 681 grids vary
and freeze the other 680. Split its two inputs as
\[
         (x_0,y_0)=(r(t),2t)+D(u,v),\qquad 0\le t<L,
\]
where \(r(t)\in[0,D)\) is one modulo four and
\(r(t)^2=1-D+8t^2\bmod 2D\). Take low pairs as
rows and high pairs as columns.

There is a choice of the fixed inputs and a rectangle
of **valid starts** on which the full weighted result has
\[
             \boxed{\operatorname{rank}_{\mathbb F_{2^{48}}}
                 >2^{132}.}
\]
This holds for either the ordinary or the reflected
mark, with the rectangle allowed to differ. The same
argument gives this bound for the indicator of a nonempty
set of marks. Thus an exact sum of products of functions
of the low pair and functions of the high pair needs
more than \(2^{132}\) terms. A linear state crossing this
cut has at least that dimension if its high-part readout
is linear. Arbitrary nonlinear mixing of the two inputs
and approximation on a random draw are outside the statement.

### The production diagonal

The [prime and pair estimates](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md) give
\(\mathbb EZ>.0013603\) and
\(\mathbb E Z(Z-1)<.0001576\) for the prime count \(Z\)
on a single uniform grid. Both false-mark uppers are
below \(10^{-7}\). Thus the probability of exactly
one prime and no other mark exceeds .0012. At such an
input the field sum is a single nonzero power.

Use the [256 equal height slices](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md).
A smallest slice has at most 20,578 real slots before
the selector. Its probability \(1/256\) exceeds the
upper on the expected number of marks on one random
grid, which is below .001361. There is a quiet grid
in this slice. Repeat it for all remaining 680 draws.
Every variable grid has at most 33,446 slots and
\(680\cdot20578+33446<2^{24}+1\). The repeats are
allowed by the independent draw law. Even a changing
number of earlier ranks has no effect on the quiet grids.

Within a slice the enlarged lists of potential signed
offsets depend only on the slice and the start modulo
three. There are at most 22,298 selected slots, including
both rows. To see the count, for height slice \(z\) and
row \(j\) put \(l=4096+24(256j+z)\), \(h=l+24\).
The maximum cells of either sign are
\[
 n_j=\left\lceil\sqrt{\min(h^2,2h^2-q^2/8)}\right\rceil
       -\left\lfloor\sqrt{\max(0,2l^2-q^2)}\right\rfloor .
\]
Sum \(2\lceil 2n_j/3\rceil\) over the two rows.
Pair distinct selected offsets **within each row**,
using a spare distinct offset if needed for a leftover.
There are at most 11,150 pairs. The extra offset need
not pass the selector. Choose it in \([-q,q)\).

## The odd modulus and the low distribution

Use \(180\cdot11150=2007000\) distinct primes
\(2^{23}\le p<2^{27}\), \(p=1,17,23\bmod24\).
The three class counts are 879,629, 880,132 and
879,790. They are all split in the real quadratic
field. Let \(H\) be \(3M\) times these primes, once
each, so \(\log_2H<54236695\). Fix a slice and
a combined pair \(c=(x_0,y_0)\bmod H\) on which the
conditional singleton event above has probability
greater than .0012. Such a choice follows by averaging.

The high coordinates range over independent integral
intervals of lengths \(R'/D\) and \(C'/(256D)\)
before imposing \(c\), since the original boundaries
are multiples of \(D\). Both lengths exceed
\(2^{54999985}\). For each low pair the two high
residues modulo \(H\) are fixed by \(c\). The resulting
numbers of high choices differ by a relative factor
below \(1+2^{-256}\) between any two low pairs.
All low pairs occur. Writing \(g_t\) for the success
fraction over these high lifts, the uniform mean over
\(t\) is therefore above \(2^{-10}\).

One cannot assume the low pair is uniform modulo \(H\).
For \(s\in(\mathbb Z/H)^2\), let \(n_s\) count \(t\)
with \((r(t),2t)=s\bmod H\). Then
\[
                       \sum_s n_s^2<5L^2/H^2.                     \tag{1}
\]
Here is a difference count proving this. Extend \(r\)
periodically in \(t\) and let \(\Delta_h\) denote a
forward difference. We have
\[
 \Delta_h r(t)\equiv
     4h(2t+h)/s_h(t)\pmod D,\qquad
 s_h(t)=(r(t+h)+r(t))/2\quad\text{odd}.
\]
For \(w=v_2(k)\) and \(w+3\le d\), the same formula
gives \(\Delta_k r(t)=4k^2\bmod 2^{w+3}\), independent
of \(t\). Thus \(2^{w+2}\mid\Delta_k s_h(t)\).
In the difference of the two fractions, the change
\(2k\) in the numerator inside the parentheses has
one less factor of two than the change of denominator.
Consequently
\[
 \min(d,v_2(\Delta_k\Delta_h r(t)))
            =\min(d,3+v_2(h)+v_2(k)).
\]
For \(w+3>d\) both first differences with step \(k\)
already vanish modulo \(D\).

An ordered unequal collision up to reversal has
\(h=Ha>0\), \(h<L\). Write \(b=v_2(a)\). The
difference \(\Delta_h r(t)\) must be a multiple of
\(H\) in \((-D,D)\) in a fixed class modulo \(2^{b+3}\).
There are at most \(2D/(H2^{b+3})+1\) choices,
each occurring at most \(2^{b+2}\) times by the
second difference. Here \(b+3<d\) since \(H>8\).
Including both orders and the exact diagonal gives
\[
 \sum_s n_s^2\le L+
 2\sum_{1\le a<L/H}(D/H+4\cdot 2^{v_2(a)})
 \le L+4L^2/H^2+8dL/H.
\]
The stated bit sizes imply (1).

For a uniform **residue pair** \(s\), select a uniform
low pair in its bucket and a uniform valid high lift
to \(c\). Give an empty bucket zero success. Write
\(g_s'\) for its mean. Cauchy and \((g_s')^2\le g_s'\)
give
\[
    \frac1{H^2}\sum_s g_s'
       \ge \frac{(\sum_t g_t)^2}{H^2\sum_s n_s^2}
       > \frac1{5\cdot 2^{20}}.                                 \tag{2}
\]

## Pairing both signs and controlling the extra lift

Allocate one prime to each pair and each of 180
coordinates. At such a prime choose \(\rho^2=2\bmod p\).
For a pair \(i,i'\) in row \(j\), choose a unique
crossed start \((x',y')\bmod p\) by
\[
  x'+R'i+\rho(y'+C'j)=0,\qquad
  x'+R'i'-\rho(y'+C'j)=0\pmod p .
\]
The two starts of the signed offsets differ by a
nonzero amount modulo \(p\), since \(0<|i-i'|<2q<p\)
and \(p\nmid R'\). Thus \(y'+C'j\) and both signed
addresses are nonzero modulo \(p\). Each norm has
a simple root as the address varies.

For cube coordinate \(b\) let \(s_b\) be the CRT step
equal to \((x',y')-c\) at its assigned primes, zero at
every other prime of \(H\), including three and the wheel.
Choose a uniform translation \(U\bmod H\) in two coordinates.
For each codeword \(w\) take the low bucket
\[
                       U+\sum_b w_b s_b\pmod H.
\]
Independently sample a low pair and its high lift
as in (2), skipping empty buckets. At the crossing
of the low row of \(w\) and the high column of \(w'\),
the combined residue is \(c+\sum_b(w_b-w'_b)s_b\).
All such crossings pass the wheel and the start
restrictions and stay in the same slice. For each
bit that goes from zero in \(w'\) to one in \(w\),
each selected slot has a forced divisor at its
allocated prime.

The code consists of all binary words of length 180
with even weight and vanishing sums of first, third and
fifth powers of the selected distinct points in
\(\mathbb F_{256}\). This costs at most 25 binary
constraints, leaving at least \(2^{155}\) words.
The powers zero through six sum to zero by squaring
and the even weight condition, so a nonempty support
of size at most seven contradicts the Vandermonde
determinant. In order of increasing weight, breaking
ties arbitrarily, a later word against an earlier one
has at least four upward changes \(u\), and at most
\(u\) downward changes.

At a selected slot a nonzero bit implies \(N=P n^2\)
with \(P=7\bmod24\), also for the reflected bit.
Every forced prime is different from \(P\).
Consequently **all \(u\) forced squares must divide**
this norm. Fix the translation, both low pairs and
the earlier high height. The high address of the
earlier word runs independently over its prescribed
class modulo \(H\). Each simple root lifts in only
one of \(p\) ways, since \(p\) occurs just once in
\(H\) and \(p\nmid D\). CRT on the high progression
index bounds the probability of all lifts by
\(2\cdot 2^{-23u}\), including endpoints. Indeed
\(54236695+27\cdot180+256<54999985\). The bound
is before conditioning on any singleton success.

For each later vertex, the expected number of
earlier crossings with any mark is at most
\[
 2\cdot22298\sum_{u=4}^{180} 2^{-23u}
      \sum_{i=0}^{\min(2u,180)}\binom{180}i
       <2.204\cdot10^{-10}<2^{-28}.                             \tag{3}
\]
The inner sum bounds the number of words at distance
at most \(2u\). Remove all vertices failing the
singleton event and the later endpoint of every bad
crossing. By (2) and (3) the expected retained number
exceeds \(2^{155-23}\). Some realization therefore has
a triangular matrix of that size with nonzero diagonal.
The argument needs no independent prime or mark model.
Independence enters only in the auxiliary choice of lifts
for constructing the minor.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisgridrank.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisgridrank.py) checked 1,673,572
second differences, 36 collision sums and 116,676
paired lifts. For the shortened code the triples
\((10,12,16)\) and \((1,6,17)\) have equal first and
third sums, and fifth sums differing by 183 in the
working basis. The norm \(2023=7\cdot17^2\) has a
nonzero ordinary mark despite its divisor 17.
The prime seven itself illustrates the excluded class.
The two crossed miniature matrices had dimensions
\(2\times24\) and \(3\times24\), both of full row
rank. All 697 position checks agreed, including
348 negative addresses and 229 holes. The pilot and
replay cost **.77 M4 CPU seconds**, .83 summed wall,
peak RSS 40,058,880 bytes. This tests components of
the proof. The production minor is existential.

## Refinement protocol after the crossed calculation

Use the same diagonal singleton event for **both**
bits, subtracting both false-mark uppers. Test whether
conditioning on success at the later vertex only still
leaves the earlier lift uniform. If it does, use all
\(2^{180}\) vertices and pay a constant expected
number of bad neighbors per success. Check the count
at one upward bit by direct weights and at two or
more by the previous binomial bound. Compare linear
deletion to a random ordering of the successful graph.
Require rank above \(2^{150}\) with the ordering.
Check both orientations on all tiny graphs through
five vertices by enumerating the orders on each graph
or counting their local minima exactly.

## Stronger bound without the code

In the diagonal argument charge both false-mark bounds
at once. The event of exactly one prime and no false
marks of either type still has probability above .0012,
and the probability of any mark of either type is below
.001361. Use a common quiet grid and a common good
diagonal. At a crossing, the same necessary square
divisibilities hold for the union of the two supports.

Use **all \(2^{180}\) vertices** in increasing weight
order. Make a graph on the successful vertices. Join
two vertices when the later low row with the earlier
high column has any mark. Condition on the translation
and on the entire later vertex, including its success.
The earlier lift is still sampled independently.
Bound its probability of causing an edge before
imposing its own success. Conditional on a later
success the summand estimate in (3) therefore still
applies, now starting from \(u=1\).

Each vertex has the same unconditional probability
of success by the uniform translation. For \(u=1\)
a word of weight \(w\) has \(w\) neighbors dropping
one bit, and \(w(180-w)\) neighbors exchanging two.
Each exchange is counted on just one end when
summed over all words. Thus the mean earlier-neighbor
count at one upward change is
\(180/2+180\cdot179/8=4117.5\). Multiplying by
\(2\cdot22298/2^{23}\) gives an edge charge below
21.89. At \(u\ge2\) the full binomial sum as in (3)
is below .028. If \(G,E\) are the successful vertex
count and edge count, this gives
\[
      \mathbb E G>2^{180}/(5\cdot2^{20}),\qquad
      \mathbb E E<22\mathbb E G .
\]
Thinning independently at rate \(1/44\) then removing
one endpoint per remaining edge would retain at least
\(\mathbb E G/88\) in expectation. For a stronger bound,
randomly order the successful vertices and keep each
vertex earlier in this new order than all its neighbors.
The retained set is independent. Its conditional expected
size is \(\sum_v(1+\deg v)^{-1}\ge G^2/(G+2E)\),
zero for an empty graph. A second Cauchy inequality
after averaging gives a retained size in expectation of
at least
\[
 \frac{(\mathbb E G)^2}{\mathbb E G+2\mathbb E E}
   >\frac{2^{160}}{225}>2^{152}.
\]
Return to the original weight order for triangularity.
This gives **rank above \(2^{152}\) for both exact
words on the same minor**, including both signed
rows and all 681 draws. It also works for any scalar
output zero on empty inputs and nonzero on every
singleton prime. All 1,099 labeled graphs of sizes
one through five passed the local-minimum inequality.
The additional run used .40 M4 CPU seconds, .42 wall,
38,764,544 bytes peak RSS. An independent
prime-researcher checked the low differences and
crossings and suggested the unconditional cube and
graph calculation.
