# Rank after the complete low word and the untwisted product

## Protocol · 2026-12-18

Work on the actual bounded high words after
extracting every common low digit. For
\(X=2^{166096417}\) set
\[
 B_i=[q^{1+X(5+8i)}]\Delta(q)^9,\quad
 0\le i<X/8 .
\]
Test also \(\Delta(q)^{17}\) and the product
with the entire remaining odd-square progression
of one arbitrary production seed. Use the
[complete radius](quadratic_line_radius.md) at
8,192 slopes. Assume only enough mean primes
to allow any half-odds success in \(2^{23}\)
positions on this uniform batch schedule.
Check the result at the .87 working assumption
too. Include any sublist whose smallest slope
is at most 1,023. Restrict columns to the true
target bound after translating the sublist.

* Seek rank above \(2^{1918000}\) at the
  58,100,000-bit cut even after all the parity
  cancellations on this window. Use only
  primes \(7\bmod8\) between \(2^{24}\) and
  \(2^{28}\), two million assigned coordinates
  and a constant-weight code with 800,000
  zeros, minimum distance 2,000. Test the
  cost of a possible second prime power by
  lifting the row. Charge the endpoint even
  when the product of additional primes is
  larger than the interval. Order the draws
  before inspecting any primality flags.
  Check the complete transfer through the
  inverse of a truncated binary series and
  charge all shifts. Distinguish the high
  coefficient rank from computation of just
  the final bit.
* Use \(a=7,9,11,13,15\) for direct rank
  tests at all binary cuts, including truncated
  intervals, actual residue selectors, shifted
  sublists and cancellation. Exercise a
  crossing with a second prime power, and
  test failure of ignoring the row carry.
  Check every seed of a small full-period
  example with \(a=43,\ I=16,\ b=8,\ L=1\)
  and the first odd multiplier above
  \(\sqrt X/16\), using slope three. For
  primes 7 and 23, verify every row and
  seed residue occupancy in each of the two
  one-zero orientations. Compare a failed
  square lift with its conditional counting
  bound. Test all crossed cells with a
  valuation-one obstruction on small actual
  windows. One local thread, no target
  powers or predictive data.

## A minor after truncation and cancellation

Let \(a=166096417,\ X=2^a,\ A=X-1\), and let
\(L\) be the product of primes \(1,7\bmod8\)
through \(2^{20}\). The seeds are \(u=u_0+2j\),
\(0\le j<J=2^I,\ I=82292722\), with \(u_0\)
the first odd integer above \(\sqrt X/(2^{14}L)\).
Write \(C\) for the number of actual primes in
a uniform batch of \(n=8192\) odd slopes
\(1\le t<2n\), with labels \(A^2-X(Lut)^2\).

Use either \(e=9\) or \(17\) and work over
\(\mathbb F_2\). Define
\[
 N(i)=1+X(5+8i),\qquad B(z)=\sum_{0\le i<X/8}
     [q^{N(i)}]\Delta(q)^e\,z^i .
\]
For any fixed query multiplier \(U=Lu'\) from
the production interval and any slope sublist
\(\mathcal S\) with minimum \(s_0\le1023\), set
\[
 \begin{aligned}
 \nu&=(X-7-U^2s_0^2)/8,\qquad T(s)=(s^2-1)/8,\\
 F_U(z)&=\sum_{s\in\mathcal S}z^{U^2(T(s)-T(s_0))},\\
 C_U(z)&=B(z)F_U(z)\bmod z^{\nu+1}.
 \end{aligned}
\]
The requested bit is \([z^\nu]C_U\). This is
the actual polynomial left after extracting the
[common low word](quadratic_line_radius_bilateral.md)
and translating by the smallest slope. The
[Gaussian equality](quadratic_line_radius_euler_sources.md)
allows either exponent at every requested label.

Take \(b=58100000,\ D_b=2^b\). For a polynomial
use row \(\ell\) and column \(c\) for coefficient
\(\ell+D_b c,\ 0\le\ell<D_b\), with absent entries
zero. Then
\[
 \boxed{\displaystyle
 1024\,\mathbb E C\ge .5 \quad\Longrightarrow\quad
 \operatorname{rank} C_U>2^{1918815}.}
\]
The hypothesis follows by expectation for any
half-odds discovery in at most 1,024 uniform draws,
even if several draws coincide. It is weaker than the
working assumption .87. This theorem concerns a
finite coefficient array for **one fixed query**.
The [seed minor](quadratic_line_radius_minor.md)
instead varies the seed to obtain different answers.

### Enough prime diagonals well below the cutoff

The one-slope case of the
[joint sieve](quadratic_line_radius_moments.md)
uses two roots, \(z=2^{41146000}\), a deleted
product below \(7.696031554\), and harmonic
constant above \(.31161166\). The endpoint
\(z^2(1+\log z)^2/J\) is below \(2^{-600}\).
For each slope, therefore, the true prime
fraction is at most
\[
 \pi_1=\frac{7.696031554}{.31161166(41146000-20)\log2}
                   +2^{-600}<8.65965\cdot10^{-7}.
\]
At most \(512\pi_1\) of the mean can come from
slopes below 1,025. Some fixed \(t\ge1025\)
has true prime fraction
\[
 \delta\ \ge\ \frac{.5/1024-512\pi_1}{7680}
     >5.84729\cdot10^{-9}>2^{-28}.
\]
At .87 the result is above \(5.28952\cdot10^{-8}\).

For every seed use
\(i(u)=(X-7-(Ltu)^2)/8\), so \(N(i(u))\) is
the actual label. The radius bounds give
\(i(u)\ge0,\ Lu>\sqrt X/2^{14}\) and
\(u'/u<1+2^{-21}\). Thus
\[
 \nu-i(u)\ \ge\ \frac{(Lu)^2}8
     \big(1025^2-1023^2(1+2^{-21})^2\big)
      >X/2^{20}>D_b .
\]
In particular every diagonal's **whole column**
is present in the completed rectangle through
\(\nu\). Prime diagonals give \(B_{i(u)}=1\).
For either exponent, if \(q=7\bmod8\) divides
\(N(i)\) exactly once, \(B_i=0\), since both
\(-1\) and \(-2\) are nonsquares at \(q\).
No primality estimate on crossed labels enters.

### Assign rows and seeds before inspecting primes

Choose \(m=2000000\) distinct primes \(q=7\bmod8\)
in \((2^{24},2^{28})\). The
[small-modulus Chebyshev estimate](https://arxiv.org/pdf/1802.00085#page=8)
used in the seed minor gives more than
\[
 \frac{(2^{28}-2^{24})/4-2.072(2^{14}+2^{12})}
      {28\log2}>3239475
\]
such primes. Put \(P=\prod_q q<2^{28m}\).
Use binary codewords with exactly \(h=800000\)
zeros. Independently for each \(q\), draw two
independent uniform residues \(R_q,r_q\).
Set
\[
 d_q=\frac{-A^2+X(Lt r_q)^2}{8X}\pmod q.
\]
A vertex \(v\) requests, at coordinate \(q\),
\[
 \begin{array}{ll}
 v_q=0&\ell\equiv R_q,\quad u\equiv r_q\pmod q,\\
 v_q=1&\ell\equiv R_q+d_q\pmod q .
 \end{array}
\]
Here \(\ell=i(u)\bmod D_b\). For each vertex the
requested pair of residue classes modulo \(P\)
for the row and \(P_0=\prod_{v_q=0}q\) for the
seed is jointly uniform. This uses the independent
row translation even when \(d_q=0\), and requires
no inverse of \(A\) or \(L t\).

Draw one seed uniformly in each compatible cell,
independently conditional on all the assignments,
**before testing any diagonal**. To count that
cell, note \(\ell=-1-T(Ltu)\bmod D_b\).
The [two signs](quadratic_line_radius_bilateral.md)
of the triangular address give exactly two seed
index classes modulo \(2D_b\) per row since
\(Lt\) is odd. In either class the step in \(u\)
is \(4D_b\), a unit modulo \(P_0\). The cell size
lies between
\[
 2\left\lfloor D_b/P\right\rfloor
  \left\lfloor J/(2D_bP_0)\right\rfloor
 \quad\text{and}\quad
 2\left\lceil D_b/P\right\rceil
  \left\lceil J/(2D_bP_0)\right\rceil .
\]
The two log-base-two slacks are at least
\(b-28m=2100000\) and \(I-b-1-28h=1792721\).
Each sampled seed thus has marginal probability
within relative \(\epsilon=2^{-1000000}\) of
\(1/J\). The chance of a prime diagonal at each
vertex is at least \((1-\epsilon)\delta\).
No claim about primes inside an individual cell
is needed.

### Charge every upper crossing, including failed lifts

For distinct vertices \(v,w\) at distance \(2d\),
there are \(d\) positions with \(v_q=1,w_q=0\).
The entry in row \(\ell_v\), column \(c_w\)
has argument
\[
 N(i(u_w))+8X(\ell_v-\ell_w)\equiv0\bmod q
\]
in each such position. If that entry is nonzero,
all these primes must lift to second powers.
Condition on the assignments and the seed of \(w\).
Since \(8X\) is a unit, the row of \(v\) must now
lie in one residue class modulo \(P T_*\), where
\(T_*=\prod_{v_q=1,w_q=0}q\). With \(P_0\)
from vertex \(v\), the conditional probability is
at most
\[
 \frac{\lceil D_b/(P T_*)\rceil}{\lfloor D_b/P\rfloor}
 \frac{\lceil J/(2D_bP_0)\rceil}{\lfloor J/(2D_bP_0)\rfloor}
 \le (1+\epsilon)(2^{-24d}+P/D_b).
\]
The endpoint term covers \(P T_*>D_b\). We charge
these events without conditioning on prime hits.

Require minimum distance 2,000. For any fixed \(v\)
there are at most \(\binom hd\binom{m-h}d\)
possible \(w\) at distance \(2d\). After multiplying
by \(2^{-24d}\) this is at most
\[
 \left(\frac{\mathrm e^2 h(m-h)}{1000^2\,2^{24}}\right)^d
       <2^{-d}\quad(d\ge1000).
\]
Summing costs at most \(2^{-999}\) per vertex,
plus \(2^mP/D_b<2^{-100000}\) for the endpoints,
both with the displayed slack factor.

The modal term in a binomial law with parameter
.4 gives \(\log_2\binom mh\ge mH_2(.4)-\log_2(m+1)
>1941880\), with \(H_2\) the binary entropy.
Greedy deletion at each choice removes at most
\[
 \sum_{d=0}^{999}\binom hd\binom{m-h}d
 \le 1000\left(\mathrm e^2 h(m-h)/1000^2\right)^{1000}
 <2^{23010}
\]
vertices, by monotonicity up to the stated radius.
Order the resulting code arbitrarily. Drop all
nonprime diagonals and the first index of every
nonzero strict upper crossing. The expected
surviving fraction exceeds \(2^{-29}\), so some
realization gives a triangular minor of order
above \(2^{1941880-23010-29}=2^{1918841}\).
On it the diagonal consists of ones. Identical
rows or columns cannot survive this construction.

### Transfer through the whole slope sum

The mask \(F_U\) has constant term one and all
its powers of \(z\) are multiples of \(U^2\).
Its inverse through \(\nu\) has at most
\(1+\lfloor\nu/U^2\rfloor\le2^{25}\) terms
since \(\nu<X/8\) and \(U^2>X/2^{28}\).
Recover \(B\) through \(\nu\) by this inverse
times \(C_U\). A shift by \(D_b k+r\), with
\(0\le r<D_b\), gives two row groups. In the
first, columns move by \(k\), and in the
second they move by \(k+1\) due to a carry.
After restricting to the complete columns used
above each piece has rank at most that of
\(C_U\). Therefore the recovered rectangle has
rank at most \(2^{26}\operatorname{rank}C_U\).
This proves the claimed bound after all leading
shifts, cancellations and truncation.

At depth through nine, all the bilateral
representatives are at most 1,023. At depth ten
one can query the child with smaller representative
and infer the other from the parent. This argument
bounds the translated product **before** optional
further residue selections. It leaves open the cost
of a specialized evaluation at the single last bit.

## Replay and cost

Use the [arithmetic replay](quadratic_line_radius_euler_minor.py)
with the [one-thread command](quadratic_line_supply.md)
substituting the script name. Ball arithmetic gave
the stated one-slope ceiling and a deletion-volume
upper bound of \(2^{22768.04}\). On miniature windows
1,784 simple obstructions forced zero, while 52
second-power cases had an occupied coefficient.
All 82 truncated products, 684 rank comparisons and
612 shift decompositions passed. Ignoring carries
changed the retained result in 413 shift checks.
For the 16-bit seed experiment both orientations
gave the required occupancy in all 4,830 cells.
There were 51,842 conditional lift bounds, with
131,072 square hits counted across all possible
column digits. The M4 used .65 CPU seconds, .69
wall seconds and 61,734,912 bytes peak RSS.

At 320 decimal GB/s even one explicit bit per
linear dimension across this cut costs more
than \(2^{1918748}\) years to stream. This rules
out an explicit low-width linear representation
for the whole array under the mean assumption.
It supplies no direct scalar cost bound and no
improvement to the [conditional discovery budget](quadratic_line_radius_moments.md).
