# Splitting the finite Gaussian sum after projection

## Protocol · 2026-12-20

Test the [one-trace construction](prime_norm_window_chirp.md)
on its existing law. Keep 65,536 rows, 4,096 target
columns, the complete anchor period, zero prior exclusions,
the same proof budget and the actual 17-bit tags. Charge
all visits when measuring a proposed speedup. Use low-priority
offline CPU controls. No production powers or new training
data. Require exact agreement of any proposed identity.

1. Split the dyadic triangular interval in half, retaining
   the two mixed products. At every scale compare direct
   positive pairs, ordered rectangles, the unordered mixed
   terms, their parent and the complete fifth-power trace.
   Test the two endpoints and seek failures on dropping the
   diagonal or one mixed orientation. Contrast a ternary
   split into the two coordinate types. Bound the loss from
   discarding all remaining diagonal descendants together.
2. At side lengths \(2^{83048205}\) and \(2^{83048206}\),
   test whether the projected mixed products can share a
   linear basis across the actual anchor interval. Target
   an unconditional rank above \(2^{166096080}\) even for
   one bit of one fixed column and the symmetric sums
   within one earlier mixed node. Use a small interior
   square, remove exact norm collisions within each tile,
   and bound the two different second moments for tile
   occupancy and global column loads. Exercise the row
   convolution on all anchors, including a zero filter.
   Check the displacement equations through singular
   classes and the effect of exact parity cancellation.
   Compare nonlinear reconstruction at bounded degree.
3. For a fixed random draw estimate how many mixed terms
   can actually be nonzero. Try a detector that follows
   a predicted angle as the full label varies, with a
   shared list of probes across all rows and target columns.
   Give it the entire TF25 residue, arbitrary adaptive
   decisions based on previous answers and a moving region
   computed with the actual anchor. Bound the hit rate
   using swept regions rather than counting fixed boxes
   alone. Check a deliberately discontinuous path.
4. Try a direct reusable representation for the surviving
   mixed terms. Include the cost of finding their addresses.
   Compare any improved price with the 15,711,162 seconds
   available in the one-trace model. Separate limitations
   of computing the component answers from evaluating
   their aggregate at one known input.

## Outcome

Only a small fraction of the mixed rectangles can matter on
one draw. On the other hand, recovering all their answers as
functions of the start has enormous rank, even after projection
onto one bit. A search that inspects a few moving squares also
fails. The [signed difference calculation](prime_norm_window_gap.md)
below this experiment changes the draw so that addresses for
all positions can be recovered jointly.

### Splitting the actual expression

Use \(R=2^{166096411},\ D=3^{70000000},\
g=3^{209590327},\ K=g/D,\ U=65536,\ L=4096\).
Draw \(0\le a<K,\ 0\le b<2^{221245369}\) independently
and uniformly. For \(0\le u<U,\ 1\le j\le L\), we want the
parity of the positive representations
\[
 (2i+1)^2+4(2t+1)^2=N_{u,j}=1+4D+8D(a+ub)+8gj.
\]
Write \(F(i)=i(i+1)/2,\ E=F(i)+4F(t),\ e_0=(D-1)/2\).
Thus \(E=e_0+D(a+ub)+gj\), and the [trace and output
bounds](prime_norm_window_chirp.md) apply on \(0\le i,t<R\).

For \(A_n(Y)=\sum_{i<n}Y^iz^{F(i)}\),
\[
 A_{2n}(Y)=A_n(Y)+Y^nz^{F(n)}A_n(Yz^n).
\]
After the same row and anchor multipliers on each child,
write the two parts as \(P,Q\). In characteristic two the
trace of their fifth power adds the traces of \(P^5,Q^5\)
and **both** \(PQ^4,QP^4\). The mixed terms describe
opposite orientations of the two intervals. Recurse on
the two diagonal blocks. At side one the diagonals vanish
because \(5(2i+1)^2\ne1\bmod3\). Alternatively separate
indices \(1\bmod3\) from the rest. Exactly one of the two
odd coordinates must vanish modulo three, so both pure
terms already vanish in this latter split. The two mixed
orientations still have to be combined.

### How much work survives on one draw?

For depth \(d\) a pair on a remaining diagonal has
\(|i-t|<R/2^d\). Fix \(k=i-t\), put \(y=2t+1\), and require
\(5y^2+4ky+4k^2=1\bmod D\). Its discriminant \(4(5-16k^2)\)
is a unit at three. There are at most two roots. For each
row, a site determines the anchor modulo \(K\), irrespective
of the target column. The probability of missing any site
by omitting all these diagonals is bounded by
\[
 \frac{4U(R/2^d)(R/D+1)}K < .00223\qquad(d=40).
\]

Let a raw report identify a site, row and column before
taking parities. For fixed \(u,b\), varying \(a,j\) covers
exactly the admissible energies \(E=e_0\bmod D\) in a
half-open interval of length \(Lg\) starting at
\(e_0+Dub+g\). In coordinates \(i+1/2,t+1/2\),
\(E=(i+1/2)^2/2+2(t+1/2)^2-5/8\). Quadrant area grows
by \(\pi/4\) per unit energy. Each \(D\)-square contains
\(4D/3\) allowed pairs by lifting the four nonsingular
solutions modulo three. Both boundary arcs have intercepts
below \(R\) and each meets at most \(8(R/D+1)\) tiles
by monotonicity. The discrepancy per partial tile is at
most \(4D/3\). Hence, for every \(b\), the mean raw count
differs from \(\pi UL/3=281104952.17754\ldots\) by less
than \(100UR/K<1/2\).

For a reader that supplies exactly these reports, abort above
\(2^{32}\) reports and XOR the 17-bit row tags into 4,096
words. Markov's inequality costs less than .06546. Even
allowing the depth-40 omission, the conditional discovery
bound from the preceding calculation exceeds
\(.63466751-.00223-281104953/2^{32}>.5669\).
At an assumed .001 second per report, only 11,416,194
whole seconds remain from the earlier acquisition budget
for finding the reports and all other outstanding work.
This counts outputs without presuming a fast locator.

## Rank after the unordered sum and the actual tag

Fix **any** column \(j\), either middle side
\(n=2^{83048205}\) or \(2^{83048206}\), and any allowed
\(b\). Put \(s=R/2^{20}\). Round
\(\sqrt{2(j+1/2)g/5}\) to the nearest multiple \(h\)
of \(4s\). Use
\[
 i\in[h+s,h+2s),\qquad t\in[h-2s,h-s)
\]
together with the exchanged rectangles. These are inside
the grid and in opposite children of the dyadic node of
side \(2^{1+v_2(h)}\) centered at \(h\). Both energies
lie between \((j+.25)g\) and \((j+.75)g\). Indeed
\(h<R/2\), and rounding and displacing change the energy
by less than \(16Rs<.15g\). In the displayed orientation
the energy is below \(5h^2/2\), in the other it is above.
For the first assertion expand in \(i+1/2-h,t+1/2-h\).
The linear term is at most \(-2hs\) and the positive
quadratic terms total at most \(10s^2\), with \(h>5s\).

Tile the displayed strip by aligned \(n\)-squares \(B\).
Let \(p_B(a)\) give the row-zero parity on \(B\) and its
transpose. It is supported inside \([K/5,4K/5]\). For a
binary linear functional \(\ell\) on the tag, the real
answer on this tile is
\[
 \sum_{u<U}\ell(\alpha^u)p_B(a+ub).
\]
Since \(Ub<K/2^{48}\), this is multiplication by a fixed
Laurent polynomial with no clipping. Multiplication by a
nonzero polynomial is injective. For \(b>0\) any nonzero
functional works because the powers span the field. For
\(b=0\) use zero-based bit two of the row sum 130564.
It suffices to bound the rank of the original tile masks.

### Removing equal norms within a tile

There are at least \(s^2/D\) allowed sites in the displayed
orientation by the complete \(D\)-square count. For a pair
at nonzero displacement \((2dH,2dJ)\) in odd coordinates
take \(d>0,\ \gcd(H,J)=1,\ r=\max(|H|,|J|)<n\).
Equality of the two integer norms implies
\[
 x=dH-JT,\qquad 4y=4dJ+HT,\qquad
 4N=(H^2+4J^2)(4d^2+T^2).
\]
Here \(T\) is an integer by coprimality. No integrality
of \(T/4\) is required. The midpoint gives \(|T|\le8R/r\).
The first factor is a unit modulo three. Thus \(N=1\bmod D\)
specifies \(T^2\bmod D\). If the residue vanishes, \(T\)
is a multiple of \(\sqrt D\). Otherwise remove its even
valuation and lift the two possible unit roots. There are
at most two progressions, spaced by at least \(\sqrt D\).
Sum over at most \(8r\) directions and \(n/r\) step sizes.
The number of ordered colliding incidences is bounded by
\[
 16n^2+512Rn(1+\log n)/\sqrt D < s^2/(4D).
\]
Each lost site has such an incidence. Opposite orientations
cannot collide by their energy separation.

### Occupancy of a tile

Let \(C_B\) count all allowed sites on \(B\) in the displayed
orientation. We prove
\[
                     \sum_B C_B^2 < 2^{10}s^2 n^2/D^2.
\]
For a nonzero shift \((2h',2k')\) with
\(|h'|,|k'|<n<D\), put \(l=\gcd(h',k',D)\),
\(H=h'/l,\ J=k'/l,\ A=H^2+4J^2\).
The number of allowed residue pairs at this displacement
equals \(l\) times the number of roots
\[
                  4v^2=A(1-l^2 A)\pmod{D/l}.
\]
In fact \(xH+4yJ=lA\bmod D/l\), and the other coordinate
\(v=xJ-yH\) gives the displayed equation. The coordinate
change has unit determinant up to sign. Each residue lifts
to \(l\) points of the original smooth conic modulo \(D\),
all satisfying the displacement condition.

For \(l>1\) the count is at most \(2l\) per shift.
Summing over powers of three using \(8n^2/l^2\) shifts
costs at most \(8n^2\). For \(l=1\) it is at most
\(2\cdot3^{v_0/2}\), \(v_0=\min(v_3(1-A),\log_3 D)\).
At level \(t\ge1\), the number with \(v_0\ge t\) is at most
\(16n^2/3^t+8n\) by choosing which coordinate is a unit,
fixing the other and lifting at most two roots. Summing
the level bounds uses \(n>\sqrt D\). Including level zero,
the scaled shifts and the zero displacement \(4D/3\), the
total is less than \(128n^2\), since
\(8+32/(\sqrt3-1)+16/(1-1/\sqrt3)+9+2<128\).
Each residue pair lifts at most \((s/D+1)^2\) times.
This proves the stated moment bound.

### A different moment for the anchor columns

A fixed anchor column has at most \(\tau(N)\) sites by the
sum-of-two-squares formula. For \(N\le4R^2,\ N=1\bmod D\),
\[
             \sum_N\tau(N)^2 \le 2^{223}R^2/D .
\]
To see this, the harmonic sums \(H_m\le m^{2/3}\) by
induction, using the derivative lower bound for the
increment at \(m+1\). Thus
\(\sum_{d\mid N}1/\tau(d)=\prod_{p^e\parallel N}H_{e+1}
\le\tau(N)^{2/3}\). Apply Hölder with exponents four and
\(4/3\) to the at least \(\tau(N)/2\) divisors up to
\(\sqrt N\). This gives
\(\tau(N)^2\le16\sum_{d\mid N,d\le\sqrt N}\tau(d)^3\).
On each prime power \((e+1)^3\le\binom{e+7}7\) by the
ratio of successive terms, so \(\tau^3\le\tau_8\).
Every \(d\le2R\) gives at most \(8R^2/(Dd)\) possible
multiples in the class, or none for \(3\mid d\).
The resulting sum is bounded by
\(128(R^2/D)(1+\log(2R))^8\), as required.

Remove columns with load above \(2^{268}\) at cost at most
\(2^{-45}R^2/D\) sites. After both removals there remain
at least \(s^2/(2D)\) sites that give genuine ones in the
unfiltered masks. Cauchy and the tile moment give more than
\(2^{-12}(s/n)^2\) nonzero rows. Any column basis of the
trimmed matrix must cover these rows. Each of its columns
covers at most \(2^{268}\). Restoring the columns and then
applying the injective tag filter proves
\[
             \operatorname{rank} > (R/n)^2/2^{320}
                                \ge 2^{166096090}.
\]
In particular, even \(2^{67}\) arbitrary shared answers
of 669,222 bits and all input bits of \(a\) give fewer
than \(2^{87}\) binary variables. Postprocessing each
tile by a polynomial of degree at most \(2^{20}\) with
fixed coefficients spans at most \(2^{87\cdot2^{20}+21}\)
squarefree monomials. This cannot recover the component
answers over the full anchor interval. Computing only the
combined XOR at one known anchor is a different problem.

## Adaptive moving squares

Give a selector \(b\), independent coins and \(a\bmod W\)
where \(W\) is the product of primes from five through
\(2^{25}\). The [wheel bounds](quadratic_line_radius_strip_grh.md)
leave \(I>2^{172245433}\) consecutive completions. On the
transcript of empty replies, allow each probe a square of
side at most \(D\) and its transpose. Its location can depend
on the actual completion, with total variation of the lower
corner in the sup norm at most \(R\) over the ordered
completions. Return all true hits in all slots. The location
itself is private to the probe. Further choices by the selector
can use previous replies.

Start a new cluster when accumulated movement reaches \(D\).
There are at most \(1+R/D\) clusters, each covered by a
\(3D\)-square containing \(12D\) allowed sites, and a
transpose. Each site hits at most one completion per row.
One query can therefore hit at most \(48UR\) completions.
The first hit must be on the empty path. The union bound
over \(2^{67}\) queries is below \(2^{-6148933}\).
Replacing all replies by empty fixes one position per
grant. Its progression has step \(8DW\), with totient
ratio below 31.01. By the [two-endpoint argument](prime_norm_window_chirp.md)
under Dirichlet GRH, including the exceptional set, the
probability of proposing a prime is below \(1.35\cdot10^{-7}\).
The variation limit and the restriction on the selector's
input matter here.

## Checks

[Replay](prime_norm_window_mixed.py) on a single low-priority M4 thread.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_mixed.py
~~~

* Eight panels gave 432 matching coefficients per split, 592
  slots, 618 representations and 216 odd parities. The 49
  levels checked 36,520 ordered rectangles, 9,128 parent
  identities and 17,896 unordered mixed groups. Of 1,197
  occupied groups, 1,195 had nonzero parity vectors. Among
  149 column comparisons, dropping the diagonal changed 85,
  dropping one direction changed 89. There were 27 cancellations
  between opposite orientations.
* All 29,040 shifts, 98 moment bounds and 22,162 secants
  passed. In 10,014 secants \(T/4\) was nonintegral. The
  divisor test ran through 100,000 integers and 511 prime
  powers. The 70-site rank test gave ranks 70, 51, 16, 4, 1
  over the five sides, with 20 filtered matrices and 26
  Boolean rank controls. Independent checks covered 520
  rank tests including 78 zero filters.
* The 36 moving paths gave 100 hits, with 24 paths exceeding
  the control variation threshold. All 15 diagonal bounds
  passed. Three timed replays used 2.49 CPU seconds and 2.63
  summed wall seconds, maximum RSS 72,892,416 bytes. Separate
  exploration and independent checks are additional. No GPU
  or Colab work.
