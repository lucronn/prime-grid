# Clipped quadratic floor sums and a search with a shorter wheel

## Protocol · 2026-12-20

Continue the [projected norm experiment](prime_norm_window_projection.md).
Use both signed axes and exact integer answers
before reduction modulo two. The main question
is whether the two steps \(1,2^s\), whose
large valuation spread escaped that experiment,
can be used to find and certify a winning label.

* For \(f(x)=ax^2+cx\) equal to \(2x^2+x\)
  or \(24x^2+9x\), count
  \(1+\lfloor(T-f(x))/D\rfloor\) on the actual
  clip \(f(x)\le T\), \(D=2^s\). Compare the
  complete-period formula with affine floors
  on residue classes, inverse horizontal levels,
  and tangent lines on consecutive subintervals.
  Use both signs, arbitrary shifts including
  negative targets, strict correction inequalities,
  zero residues and ties. Test a one-bit saving
  in the affine cutoff by using \(y(y-1)\).
* In a tangent block of length
  \(1+\lfloor(D/a)^{1/3}\rfloor\) the possible
  corrections should lie on one lattice line.
  Use exact counts and bisection to recover
  the two first members. Count the full line
  by an integer quadratic inequality. Include
  singular slopes, nonprimitive ambient differences
  and a larger block producing a triangle.
  Aim for worst single-target exponent \(3m/5\)
  for at most \(2^m\) axis sites, counting every
  invoked subproblem and intermediate integer
  size. Price all \(2^w\) outputs when the
  period divides their spacing, including the
  cost of recovering the first nonempty address.
  Compare sharing nested clips and individual
  dyadic evaluations. Include the high-period
  tail where this sharing requires a correction.
* Check the proposed reductions against direct
  integer counts at depths through at least 15.
  Include equality endpoints, unrelated signed
  subintervals, full and partial blocks and
  independent positive norm counts. Test the
  full-window sweep against separate target
  reads, including failure across a missing
  period bit. Reject an identity on one mismatch.
* A proposed formal section identity would
  also have to work after releasing some fixed
  odd wheel residues. Separately test a genuine
  alternative draw through \(2^{16}\) with the
  same proof depth range and shortened interval,
  \(2^{14}\) high slots and a longer low word.
  Calculate the odd wheel width and ratio in
  two ways. Use Dirichlet GRH for the single
  rate and sieve levels from the actual low
  length for pairs. Find the least independent
  window count for net .50 after .002 extra
  joint reader loss. Check the preceding count.
  Include proof and replay, input, storage,
  false marks, distance, setup and execution.
  Compare nearby widths and a deeper wheel.
* On this new draw test a mixed difference
  with five raw directions. Cancel each of
  **two arbitrary steps** in the projected
  rational product at its first available
  direction. Count all translated endpoints,
  powers above the last cut, cyclic aliases,
  equal valuations and odd divisors. Attempt
  to extend to more steps for sparse outputs.
  Predict the prime-first upper below .50 on
  a ten-by-ten-by-ten-by-ten-by-ten grid even
  with free evaluation. Compare neighboring
  sizes. For a sparse output price arbitrary
  choice among the flags via the companion
  calculation. Specify how far the result
  transfers to the original fixed TF25 draw.
  A failure on the more extensive section alone
  cannot exclude success on a restricted subset.
* Check these cancellation statements on
  exhaustive small-word samples, including
  repeated factors, negative origins, finite
  endpoints and a missing odd factor. Check
  the rotation of residues, translated support
  counts and independent mixed differences.
  Use one low-priority offline M4 thread,
  no accelerator, cloud or target labels.
  All tests are arithmetic controls.

### Revision after the initial replay

All arithmetic and folded-period controls to
this point passed, as did the TF16 crossover.
At four steps the support audit stopped at
the chosen exception margin. The rarity debit
\(2^{-256}\) had been multiplied by all endpoint
and grid factors as well as the generous terms
budget. Move this support cut to \(m+320\),
and allow up to 32 denominator factors grouped
by the first translation that cancels them.
Charge the number of occupied groups rather
than the individual steps in the support count.
Retain every endpoint. Use a separate test of
a cyclic product against unfolded aliases.
Compare sparse lists using a random multiplier
of 25 bits even if the wheel is smaller. Keep
the loss from every prime dividing a nonzero
multiplier gap. Check the local Euler inequality
on small singular tuples and charge the revised
grid and input lengths. Recheck the adjacent
window count by upper as well as lower rounding.

### Five occupied groups after the second replay

At TF16 the four-group ceiling is .039230
for one expected flag with 32 random bits.
Multiplication by sixteen would exceed half.
Test a prime-researcher's suggestion on the
same draw with five occupied groups, 17
directions spaced by 13,200,000 and 32 random
bits. A successful choice uses at least one
prime flag. Bound prime companions using the
shifted pair estimate and apply the factorial
moment tangent only to composite flags, retaining
the unknown success probability in the mean
list budget. Use order 18 and pivot 21,512.
Compare the unsplit tangent and TF20. Check
the new inequality exhaustively on small
binary cubes, including a choice after seeing
every label. Challenge the missing-period,
singular-slope and translated-support cases
separately. All other charges stay as above.

## Result

The clipped count has an exact algorithm with
worst single-address exponent \(3m/5+O(1)\)
up to polynomial bit costs. It uses integer
arithmetic on each line of possible corrections.
A window can share this work. The larger axis
still gives a leading exponent near **99.66
million**. Recovering one exact axis this way
also leaves the other axis to be supplied.

On the alternative TF16 draw an accurate
ordinary norm bitmap would give a conditional
discovery floor of **.50067196**. With the
specified fixed formulas containing at most
two arbitrary steps per term and at most one
genuine theta per term, the probability that
the first flag is prime is below **.466275**,
even allowing free evaluation. The TF20
figures are .50055233 and .480565. A separate
sparse-output test on TF16 reaches five groups
of steps and permits any choice from the list.
These bounds use the additional random bits
available after reducing the wheel.

## One exact axis

Take \(f(t)=at^2+ct\) equal to \(G(t)=2t^2+t\)
or \(F(t)=24t^2+9t\) on a centered integer
interval of length at most \(2^m\). Write
\(D=2^s\) and \(\Theta_f=\sum_t Z^{f(t)}\).
Compute the integer
\[
 C(T)=\sum_{t\in I(T)}\left(1+\left\lfloor
          \frac{T-f(t)}D\right\rfloor\right),
 \qquad I(T)=\{t:f(t)\le T\}.
\]
This is the coefficient of
\(\Theta_f/((1-Z)(1-Z^D))\). Reduce modulo
two at the end. For \(ax^2+bx+c'\le0\) with
\(a>0\), a negative discriminant gives the
empty set. Otherwise use \(|2ax+b|\le
\lfloor\sqrt{b^2-4ac'}\rfloor\) and directed
integer divisions before intersecting with
the domain. This works on both signed tails.

Since \(a\) is even and \(c\) odd, the difference
quotient \(a(t+u)+c\) is odd. Every \(D\)
successive indices permute all residues. A run
of length \(n\) divisible by \(D\) contributes
\[
        n+\frac{nT-\sum f(t)-n(D-1)/2}{D}.
\]
This is the [complete-period reduction](prime_norm_window_projection.md).
Only the residual interval needs further work.

### Three ways to sum the remainder

* Put \(p=\max(0,\lfloor(s-\nu_2(a))/2\rfloor)\)
  and \(S=2^p\). Visit each occupied class once,
  writing \(t=t_0+Sy\) from its first member.
  Use the affine approximation
  \(f(t_0)+(Sf'(t_0)+aS^2)y\).
  The residual \(aS^2y(y-1)\) is divisible
  by \(D\), even in the case where \(aS^2\)
  alone lacks one power of two. Sum the
  affine floors by [Euclidean descent](pell.py)
  and subtract the exact summed residual over
  \(D\). This uses at most \(2^p\) classes.
* For each horizontal level \(j\ge0\) count
  \(f(t)\le T-jD\) by the same clip. Subtract
  the initial whole levels using the maximum
  of \(f\) at an endpoint. The minimum is
  attained at zero or its nearest point on
  the clipped interval for these quadratics.
  At most \(O(1+2^{2m-s+3})\) levels remain,
  independently of the offset.
* For the tangent method partition consecutive
  sites into blocks of length at most
  \(R=1+\lfloor(D/a)^{1/3}\rfloor\). At the
  block start \(t_0\) let \(U(x)=T-f(t_0)-
  f'(t_0)x\). For block length \(n\) put
  \(W=a(n-1)^2\). The count from the affine
  floors of \(U(x)/D\) overstates the answer
  by one exactly when
  \(y=U(x)\bmod D<ax^2\). Indeed \(ax^2\le W\le D\)
  for a nonsingleton. The permitted error
  equality \(y=ax^2\) contributes zero.

For the last method, restrict to \(0\le x<n\),
\(0\le y<W\) on the affine lattice
\(y=U(x)\bmod D\). Take zero correction if
\(W=0\). The determinant of differences of
three lattice points is divisible by \(D\).
Its absolute value is at most \((n-1)(W-1)<D\),
by maximizing twice triangle area at rectangle
corners. All points therefore lie on one line.
For each prefix of length \(j\) their count is
\[
      \sum_{x<j}\left(
       \left\lfloor U(x)/D\right\rfloor-
       \left\lfloor(U(x)-W)/D\right\rfloor\right)
       \quad (x\ge0).
\]
There is at most one per column. Count all,
handle zero or one directly, and bisect for
the first two members otherwise. Their difference
\((d_x,d_y)\) generates the lattice on the
line, since any intervening lattice point
would be inside the convex box. Its ordinary
coordinate gcd may exceed one. If there are
\(l\) members starting at \((x_0,y_0)\), remove
from \(l\) exactly those \(0\le i<l\) with
\[
          a(x_0+i d_x)^2-y_0-i d_y\le0 .
\]
This last clip again takes one discriminant.
The argument also handles horizontal lines
and noninvertible slopes.

### Shared targets and price

The tangent pass uses \(O(1+2^{m-s/3})\)
blocks. Each takes \(O(1+s)\) affine floor
sums plus one square root and polynomially
many bit operations in the operand lengths.
For \(O(m+s+w)\)-bit targets the running
counts, moment sums, line arithmetic and
discriminants all have \(O(m+s+w)\) bits.
For longer offsets charge the extra input
length. The calculations can stream with
polynomial space. Minimizing the three costs
has worst exponent \(3m/5+O(1)\) near
\(s=6m/5\). Affine and level summation alone
would give \(2m/3+O(1)\).

For \(P=2^w\) targets spaced by \(Q>0\)
with \(D\mid Q\), the clips are nested.
Update the previous integer answer by adding
\(|I(T)|Q/D\) and handling only the two
new ends at \(T+Q\). These pieces are
disjoint across the sweep. Fresh partial
blocks cost at most two per transition.
Allow \(P\) reads to reduce the counts and
recover the first set bit. The smaller of
\[
        P2^{s/2},\qquad P+2^{m-s/3}
\]
has worst exponent \(3m/5+2w/5+O(1)\).
The crossover \(6(m-w)/5\) lies below
\(\nu_2 Q\) on both new draws and the original
TF25 draw. Above \(\nu_2 Q\) use the horizontal
count per target, at most \(O(P(1+2^{2m-s+3}))\).
At \(m=166096402\), integer proxies
\(\min(w+\lfloor s/2\rfloor,m-\lfloor s/3\rfloor)\)
peak at 99,657,841, 99,657,847 and 99,657,850
for \(w=0,14,22\). These are leading cost
estimates for one sum or sweep. An explicit
pass through even \(2^{99657840}\) classes
exceeds a year's bit traffic at 320 GB/s by
a factor above \(2^{99657770}\).

Taking differences at 1 and \(D\) recovers
\([Z^T]\Theta_f\). To read the norm still
requires the second set of weights. For a
fixed input, the [minimal interpolant](prime_norm_window_projection.md)
uses the exact requested answers to select
its monomials. The following test addresses
choosing a formula before sampling.

## A draw with more free low bits

Set \(k=166096420,\ H=2k,\ X=2^H,\ m=k-18,\)
\(h=110944625,\ d=h+4\). Take the odd
primorial \(R\) through \(Y=2^v\), for
\(v=16,20\), and let \(w_R\) be its bit length.
Use
\[
 \begin{aligned}
 L&=2^hR,\quad M=32L,\quad b=H-85-h-w_R,\quad B=2^b,\quad Q=LB,\\
 N_*&=M\lceil X/(2^{33}M)\rceil+2^d c_0-1,\quad A_*=(N_*-31)/32,\\
 T_{ij}&=A_*+La_i+Qj,\qquad N_{ij}=32T_{ij}+31 .
 \end{aligned}
\]
Choose the odd \(0<c_0<2R\) by CRT so \(N_*\)
is one at three, two at five, three at seven
and one at all remaining odd wheel primes.
Use \(t\) independently uniform \(a_i<B\)
and \(0\le j<P=2^w\), \(13\le w\le16\).
There are \(J=tP\) addresses, zero prior
exclusions and no further sieve.
As \(2^{H-86}<Q<2^{H-85}\), every label
lies in \((2^{H-33},2^{H-32})\), above
\(10^{99999999}\), with \(N=31\bmod96\).
Each window has distinct labels and collisions
between windows require identical words. Their
probability is at most \(\binom t2/B\). Use
independence of the draws with replacement
in the calculation below.

At these labels
\[
       32(G(r)+F(u))+31=4(4r+1)^2+3(16u+3)^2 .
\]
Use the [signed chart](prime_norm_window_batch.md)
with centered lengths \(2^m,2^{m-1}\), excluding
the right endpoint. It counts every positive
representation once at equality. Each prime
has odd parity. The [ordinary composite mark](prime_row_lambert.md)
requires \(pf^2\) with \(f>Y\).

### Single and pair bounds

Write \(\rho=M/\varphi(M)\), bracketed by
\(\rho_-\) via downward rounding with 80
fractional bits after each prime and
\(\rho_+=\rho_-(1+10^{-12})\). The
[reciprocal check](prime_cube_compact.py)
rounds independently by blocks of 512. A
product tree also checks the streamed widths.

| Wheel | \(w_R\) | \(b\) | \(\rho\) approximately |
|---|---:|---:|---:|
| TF16 | 94,026 | 221,154,104 | 19.75767042 |
| TF20 | 1,510,927 | 219,737,203 | 24.69229638 |

Under Dirichlet GRH the [two-endpoint bound](quadratic_line_radius_strip_grh.md)
has error at most \(2^{k+29}/B<2^{-180}\)
per position. Use
\[
 u=\frac{\rho_-}{H\log 2}-2^{-180},\qquad
 v_1=\frac{\rho_+}{(H-33)\log 2}+2^{-180}.
\]
The resulting single prime intervals rounded
outwards are \([8.58064644,8.58064731]10^{-8}\)
and \([1.07237270,1.07237282]10^{-7}\).
The odd cofactor \((N+1)/2^d\) varies in
steps \(2R\) so it is uniform on the odd
residues modulo \(2^d\). Since \(3d-H=641047\),
the [distance screen](prime_cube_certificate.md)
costs less than \(2^{-60}\) jointly for
\(J<2^{30}\). Thus each fixed slot admits
more than \(2^{b-24}\) proof-eligible prime
words under the hypothesis.

Use the [additive sieve](prime_norm_prefix_message.md)
at level \(2^{109000000}\), with
\[
 \gamma=\frac{\rho_+}{109000000\log 2},\qquad
 \eta=2(1+2^{-700})\gamma^2.
\]
The square of the level divided by \(B\)
is below \(2^{-700}\). Each within-window
nonzero gap in raw words is \(B(j-j')\),
whose prime support lies in the wheel.
Thus the pair upper is \(\eta\) without a
prime distribution hypothesis. The composite
debit per slot is
\[
           e=\frac{\rho_+}{(H-289)Y\log 2}+2^{-127}.
\]
For \(Y<f\le2^{128}\) divide through by
\(f^2\) on its one admissible index class,
bound the main term using \(\sum f^{-2}<1/Y\)
and charge endpoint errors at most
\(2^{k+29}(1+128\log 2)/B\) as in the
[cofactor split](prime_norm_window_batch.md).
The larger tail costs at most
\(2^{-128}+2^k/B\). The resulting bounds
are \(1.309304\cdot10^{-12}\) and
\(1.022696\cdot10^{-13}\) rounded up.

### Crossover and calendar

The chance of at least one prime in a single
window is at least \(a=Pu-\binom P2\eta\)
by the first two inclusion-exclusion terms.
For independent windows use the net lower
bound
\[
         1-(1-a)^t-Je-2^{-60}-.002002-.002.
\]
This assumes the reader can produce the true
bitmap on time with joint loss at most .002.
The .002002 execution allowance and hardware
prices are projections. The replay bounds
both rounding directions at 100 binary places
and checks every smaller count for this formula.
Figures below are rounded to nearest.

| Wheel | \(w\) | \(t\) | \(J\) | At \(t-1\) | At \(t\) | First-flag ceiling for two groups |
|---|---:|---:|---:|---:|---:|---:|
| TF16 | 13 | 1,004 | 8,224,768 | .49973826 | .50008480 | .46582576 |
| TF16 | 14 | 506 | 8,290,304 | .49998378 | .50067197 | .46627449 |
| TF16 | 15 | 256 | 8,388,608 | .49901379 | .50037460 | .46694758 |
| TF16 | 16 | 132 | 8,650,752 | .49943028 | .50207669 | .46874251 |
| TF20 | 13 | 805 | 6,594,560 | .49983251 | .50026483 | .47995246 |
| TF20 | 14 | 406 | 6,651,904 | .49969457 | .50055233 | .48056500 |
| TF20 | 15 | 206 | 6,750,208 | .49843608 | .50012741 | .48161507 |
| TF20 | 16 | 107 | 7,012,352 | .49873007 | .50199669 | .48441527 |

Charge a 365-day year on one M4 thread and
one T4, 75 days of reserve, three hours for
setup, 20 seconds per input, two per handoff
and four .001-second actions per position.
The [trace-three proof and independent signed replay](prime_cube_compact.md)
each use at most 553,440,983 squares and
774,689,161 linear steps at .0066899224 and
zero to .001 seconds respectively. These are
\(2l+z,3l+z\) with \(l=H-32-d-1,\ z=d-2\).
The wheel and random words can stream and
the first flagged word can be retained.

| At width 14 | TF16 | TF20 |
|---|---:|---:|
| Random input bytes, rounded up per word | 13,987,997,078 | 11,151,663,306 |
| Full bitmap bytes | 1,036,288 | 831,488 |
| Seconds left for acquisition and retries, rounded down | 16,046,574–17,595,952 | 16,055,327–17,604,705 |
| Full direct schedule in T4 years, rounded | 973,322–1,176,975 | 780,966–944,371 |

The last row charges one complete primary
per position and a single independent replay
with the same one-time overhead. It budgets
the full list sufficient for the conditional
50% calculation. An early success can stop
the run sooner. Both direct budgets exceed
the earlier [direct pilot](prime_near_stream_order.md).

## A bound on choosing the first flag

At each address evaluate the XOR of at most
\(2^{134}\) terms. A term is a coefficient
at \(T_{ij}\) of a shifted product, optionally
including **one** genuine \(\Theta_G\) or
\(\Theta_F\). Allow up to 32 additional factors
of the forms
\[
      (1+Z^p)^{-1},\qquad
      \sum_{j=0}^{l-1}Z^{jp},\qquad
      p=2^u v',\quad v'\mid R .
\]
Use the binary field, arbitrary integer shifts,
repetitions, lengths and orientations, normalizing
to positive steps with the corresponding monomial
shift. Take reciprocal expansions bounded below.
For finite products also permit folding modulo
\(Z^C-1\) for any multiple \(C\) of \(Q\).
A product without steps can use a length-one
factor of step one. Spurious exponents, errors
and coincidences are allowed. Fix all lists
and the common scan order before drawing the
words, possibly with independent coins. A win
means the first flag is prime. All later work,
including the proof, is granted free for this
upper bound.

### Cancellation and counting

Use \(r\) directions with \(z_i=i\delta\),
\(0\le i<r\). At every vertex of a \(q^r\)
grid translate **all** words together modulo
\(B\) by the raw displacement
\[
        \sum_i x_i R_i 2^{z_i+5},\qquad
        0\le x_i<q\le16,\quad
        1\le R_i\le2^{64}.
\]
Use independent uniform multipliers. Every
vertex retains the draw law. The spacings
make vertices distinct. All displacements
are below \(B/2^{500}\) by the checked top
cut, so wraps cost less than \(2^{-480}\)
jointly by monotonicity and a union over
the words.

At a vertex with all \(x_i>0\), the contrast
against zero in each direction is the top
coefficient of the product after multiplication
by
\[
            \prod_i(1+Z^{L x_iR_i2^{z_i+5}}).
\]
Here the top coefficient means evaluation
at the largest translated address. Assign
each step to the first group with \(u\le
h+z_i\), or to one final tail group if none
qualifies. Limit the number of occupied groups
**including the tail** to \(g\) separately for
each term. A single multiplier cancels every
denominator in its assigned group since
\(1+Z^{v'}\mid1+Z^R\) and the sum of the
multiplicities \(2^u\) is at most
\(2^{h+z_i+5}\). The quotient has degree
below \(L2^{z_i+73}\) and support on multiples
of \(2^{u_i}\) for that group's least valuation
\(u_i\). Keep all finite endpoint binomials
and all unused multipliers, at a cost of at
most \(2^{32+r}\) translates. For folded
products cancel in polynomials before reducing
modulo the cycle.

If the least valuation \(u\ge m+320\), a
fixed vertex can be nonzero on a fraction
at most \(2^{-320}\) of starts. The low \(h\)
bits restrict the theta coordinate to at most
\(2^{m-h}\) values by its odd difference
quotient. Each forces the word into one residue
modulo \(2^{\min(u-h,b)}\). The same estimate
works without a theta and after folding.
A union over the corners is covered by the
translate allowance.

Otherwise there is a first occupied ordinary
group, say \(i\). Fix every other translate.
On the physical progression the first quotient
gives at most
\[
                        2^{m+z_i+73-u}
\]
possible words. For \(u\le h\) there are at
most \(2^{m-u}\) compatible theta indices and
at most \(2^{z_i+73}\) words per index by
the interval length. For \(u>h\) there are
at most \(2^{m-h}\) indices and the interval
must also respect one word residue of step
\(2^{u-h}\). All lengths used in the upper
bound divide into whole periods at this
precision. Reduction by a multiple of \(LB\)
preserves these restrictions. Since \(\delta<h\),
\(z_i-u\le0\) even if the first group is late.
Each further quotient contributes at most
\(2^E,\ E=w_R+\delta+73\) monomials, because
its least valuation exceeds \(h+z_i-\delta\)
using its own index \(i\).

If the tail is present, its every contribution
preserves residues modulo \(2^{h+z_{r-1}}\).
Count compatible starts modulo \(2^{z_{r-1}}\)
instead. The first quotient now has at most
\(R\) times the previous number of choices.
For each compatible theta index its exponents
are in one class modulo \(2^{\max(h,u)}\)
over the degree interval of length
\(R2^{h+z_i+73}\). The odd \(R\) is invertible
in solving for the word residue. No count of
tail monomials is needed.

Thus a bound for the base-two log of the
exception per term and contrast, with all
translations included, is
\[
 32+r+\max\left\{-320,\ m-b+73+(g-1)E,\quad
          m-z_{r-1}+w_R+73+(g-2)E\right\}.
\]
At \(g=2,r=5,\delta=43000000\) it is at most
\(-283\) for each wheel. This covers all
two-step terms regardless of their separation.
The larger-group cases below also leave a
joint exception below \(2^{-60}\), including
wraps, \(2^{134}\) terms per address, fewer
than \(2^{30}\) addresses and at most \(2^{20}\)
tested contrasts. The multipliers are an
analysis device and need no generation in
the search.

### Rank and repeated successful positions

On a good grid every predicted column has
zero mixed differences, hence lies in a space
of dimension \(q^r-(q-1)^r\). Indeed the grid
values with at least one zero coordinate
determine the rest. Rows with distinct first
flags are independent by their leading ones.
Any excess successes therefore require repeated
prime positions on vertex pairs, as in the
[grid rank proof](prime_norm_window_projection.md).

For a nonzero raw gap \(W\) the additive sieve
gives a pair upper
\(\eta\prod_{p\mid W,\ p>Y}(1-1/p)^{-1}\).
Extend the trimmed interval of nonwrapping
origins to the full \(B\) words when taking
the upper. The log of the product is bounded
by \(X_1=\sum_{p\mid W,\ p>Y}1/(p-2)\).
Fix all but one differing multiplier. Its
coefficient is invertible at every \(p>Y\),
giving divisibility probability at most
\(1/p+2^{-64}\). Extending the sums to
integers up to \(2^b\) yields
\[
           E X_1\le 2(1/Y+(1+b)2^{-64}).
\]
The [Rosser–Schoenfeld bound](quadratic_line_radius_strip_square_budget.md)
gives product below 40 through \(2^{32}\).
Larger primes contribute log at most
\(b/(32(2^{32}-2))<.002\), so the full
product is below 41. Its excess over one is
at most \(41X_1\) by \(1-e^{-x}\le x\).
Use \(\eta'=\eta(1+82(1/Y+(1+b)2^{-64}))\).
The resulting unconditional first-flag bound is
\[
       1-(1-1/q)^r+\frac{q^r-1}{2}J\eta'+2^{-60}.
\]
For five directions \(q=10\) minimizes this
over \(2\le q\le16\) in all eight rows.
The larger-grid repetition charge offsets
the gain in the rank fraction. At width 14
the averaged pair upper is below
\(1.369433\cdot10^{-13}\) on TF16 and
\(2.136403\cdot10^{-13}\) on TF20.

## Any choice from a sparse list

Use width 14 and a binary cube. Let \(G_0\)
bound the expected **total** number of flags.
On a good cube each flag at the base has a
flag at the same address on at least one
other vertex by parity. For each of the
\(2^r-1\) nonempty masks freeze all but one
participating multiplier and average that
multiplier from 1 through \(A=2^\lambda\).
The translated words are uniform independently
of it. For each translated address \(j\), let
\(Y_j\) count multipliers giving an original
prime when the shift is reversed. Dropping
wrap constraints enlarges the upper. Even
the extended labels stay above the sieve
level by the bound on the whole word span.

The [factorial moment calculation](prime_norm_hidden_window.md)
can be extended beyond \(\lambda=v\). For
\(2\le l\le32\), use
\[
 \begin{aligned}
 x_l&=\begin{cases}
  0&\lambda\le v,\\
  \binom l2\lambda/(v(2^v-1))&\lambda>v ,
 \end{cases}\\
 E\sum_j\binom{Y_j}l&\le M_l
      =J\binom Al(1+2^{-700})l!\gamma^l/(1-x_l).
 \end{aligned}
\]
For each distinct multiplier tuple, form the
harmonic sum on \(l\) variables with product
at most the sieve level. Its unrestricted
value is at least the \(l\)-th power of the
log of the level divided by \(l!\), by
iterated integral comparison. Exclude wheel
primes from every variable. Additionally exclude
from variable \(j\) primes outside the wheel
dividing a gap to an earlier multiplier. The
frozen translations cancel in these gaps.
At a prime with \(\nu\) distinct forbidden
classes, exactly \(\nu\) variables remain.
Grouping by radical costs at most
\((p/(p-1))^\nu-1\le\nu/(p-\nu)\) locally
by Bernoulli's inequality. Removing the extra
prime powers loses at most \(\exp(x_l)\le
1/(1-x_l)\), since a gap below \(2^\lambda\)
has at most \(\lambda/v\) such primes and
each costs log at most \(1/(2^v-1)\).
This accounts for singular tuples uniformly.

For an integer pivot \(n\ge l-1\) use the
supporting line of the discrete binomial
function at \(n,n+1\). Put
\[
       B_l(n,G_0)=\frac1A\left[
          G_0\left(n-\frac{\binom nl}{\binom n{l-1}}\right)
              +\frac{M_l}{\binom n{l-1}}\right].
\]
Apply the line at the flagged addresses and
bound their moment sum by the full sum.
Only the mean list size occurs. The probability
of any prime among the flags is at most
\((2^r-1)\min_{l,n}B_l(n,G_0)+2^{-60}\),
also capped at one. This permits selection
using the entire input and even the true
primality labels. At 32 random bits the
bounds rounded up are as follows.

| Wheel | \(g\) | \(r\) | \(\delta\) | \(G_0=1\) | \(G_0=2\) | \(G_0=10\) |
|---|---:|---:|---:|---:|---:|---:|
| TF16 | 2 | 5 | 43,000,000 | .000149 | .000286 | .001293 |
| TF16 | 3 | 9 | 25,000,000 | .002448 | .004704 | .021307 |
| TF16 | 4 | 13 | 17,100,000 | .039230 | .075396 | .341525 |
| TF20 | 2 | 5 | 43,000,000 | .000184 | .000352 | .001592 |
| TF20 | 3 | 10 | 24,000,000 | .006047 | .011614 | .052516 |
| TF20 | 4 | 14 | 15,800,000 | .096836 | .185981 | .841025 |

For the four-group TF16 ten-flag test, 16
random bits give a vacuous upper, 25 bits
give .358616, and 32 bits give .341525 at
order 15 and pivot 17,907. At TF20 the
four-group ten-flag test still misses half.

### Separating prime and composite companions

For TF16 take \(g=5,r=17,\delta=13200000\),
\(G_0=1,\lambda=32\). The previous estimate
alone gives .627738. Let \(s_0\) be the
probability of a prime among the flags.
The expected number of **composite** flags
is at most \(1-s_0\). Apply the same supporting
line only to those flags, still charging the
entire factorial moment without conditioning.
A prime companion instead implies two primes
at the same position on the given shift,
so use a pair charge per mask.

For this pair estimate split the singular
product at \(2^{40}\). The product below the
split is at most 50 by the same Mertens bound.
Use \(\log(p/(p-1))\le1/(p-1)\) and sum over
all integers, using the telescoping main
term \(1/(p(p-1))\). With 32 random bits
the mean total inflation is at most
\[
    I=\frac{1+50(1/(Y-1)+(1+40\log 2)/2^{32})}
           {1-b/(40(2^{40}-1))}<1.001 .
\]
The denominator accounts for every prime
above the split. With the registered pivot,
\[
 \begin{aligned}
  s_0&\le (2^{17}-1)\left[J\eta I+
         B_{18}(21512,1-s_0)\right]+2^{-60}\\
     &\le .165002878+.620046336(1-s_0).
 \end{aligned}
\]
Thus **\(s_0<.484585\)**. At TF20 even
granting the same mixed difference identity,
the numerical expression gives .941477.
The TF20 support estimate also lacks the
required margin for these five-group cuts.

Both prime-researcher reviews obtained the
split and checked why it requires a different
pair estimate from the factorial moment.
They also checked a limit of the current
support count. At 16 directions with five
groups, even omitting all wheel and safety
charges, the largest four of the 15 gaps
would need sum at most \(b-m\), and the
smallest twelve would need sum at least \(m\).
The latter sum is at most \(3(b-m)<m\) by
averaging. Unequal spacings cannot fix these
two inequalities.

## Transfer and replay

The probability ceilings concern the specified
draw, address and formula classes. A universal
identity for an entire dyadic section must
also hold on the shorter-wheel addresses in
that section. One may keep the old origin
when \(h\) agrees, since it obeys the same
unit conditions and lies well inside the
interval. This rules out a universal replacement
of the stated kinds using, for example, just
steps \(1,2^s\). The original repeated TF25
law tests much sparser addresses. An identity
special to that set, steps carrying additional
odd divisors, formulas chosen after seeing
the words, and the two genuine theta factors
together require separate analysis.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_floors.py
~~~

The [replay](prime_norm_window_floors.py)
uses seeds 228 and 2281. These are exact
arithmetic controls and rational forecasts.
No fitting, holdout selection or physical
prime observations enter the calculations.

* All 1,824 clipped panels through depth 18,
  608 signed unclipped sums, 996 horizontal
  counts and 2,736 shared addresses agreed.
  There were 508 clip ties. The 42,168 blocks
  contained 22,815 strip candidates and 10,819
  actual corrections. Of 5,706 multi-point
  lines, 757 had nonprimitive ambient steps.
  Enlarged blocks produced 256 noncollinear
  examples. An independent prime-researcher
  replay with a more conservative width agreed
  on 700 panels, 42,250 blocks, 439 lines,
  3,006 corrections and 1,739 strip false hits.
* There were 48 full rotations and 384 extra
  even-slope tests. Ignoring the old-clip update
  changed 349 parities, and dropping one period
  bit failed 20 times. The mixed difference
  recovered 1,248 single-axis coefficients.
  All 312 signed norm counts agreed with an
  independent positive-coordinate enumeration.
* The cancellation replay checked 144 terms
  at 17,935 nonnegative sites, 66 cases with
  a tail and 144 cyclic products including
  63 beyond one full turn. Removing a necessary
  odd divisor failed. The extra odd charge
  mattered on 84 of 126 translated support
  panels. All 1,116 local prime comparisons,
  including 122 singular ones, and 4,096
  two-column split checks passed.
* Four low-priority offline runs on one M4
  thread, including the first support-margin
  stop, took **5.76 CPU seconds**, 5.88 summed
  wall seconds and 59,457,536 bytes peak RSS.
  Agent checks are separate. There was no GPU
  or cloud use. The final replay reproduced
  all preceding successful metrics and added
  the priced full direct schedules.
