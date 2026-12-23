# Prime witnesses for a single fixed prefix, after screening

## Protocol · 2026-12-19

The [individual-stride minors](quadratic_line_radius_strip_singular_cube_input.md)
use composite marks and the simplest ones vanish
under the common gcd screen. For the [one-deletion
grid](quadratic_line_radius_strip_singular_cube_grid.md) allow both long
inputs to vary. Fix **one** prefix length, residue
and decimation before sampling. Seek genuine prime
diagonals even on the initial query, including
after an exact common-factor screen. Test the
actual binary cuts of both the requested degree
and the deleted factor's degree, with unprojected
addresses. Compare with a cut of the two inputs.

Use unordered pairs of residues at supplementary
primes above the wheel, as in the [prime-cut
argument](prime_rank.md), now with two-component
residues. For the raw Euler output impose
\(N_0=p\eta,\ S=0\bmod p^2\) at a crossed pair
with \(\eta\) nonsquare. For the screened output
impose only \(N_0=S=0\bmod p\). At a single joint
cut predict binary rank above \(2^{1100000}\)
on raw answers and above \(2^{2200000}\) after
screening. Seek bounds for every \(1\le n\le2^{22}\),
\(0\le k\le24,\ 0\le a<2^k\). Count valid draws
by single and pair estimates. Do not assume an
independent prime law or fixed-stride uniformity.

* Use integer bounds on prime supply, products
  and all four free side lengths after freezing
  a band of each input. Transfer to actual
  addresses by accounting for carries. Compare
  ignoring the carries. Include the first-stage
  prevalence of exact clean singletons, any
  implications for a successful search, and the
  cost of reading an explicit separated representation.
* In miniature take \(D=2^d,\ m=3D\), with
  \(d=17,19\) and fresh \(21,23\), 12-bit low
  and high coordinates, a band of three frozen bits,
  \(X=2^{28}m\) and \(C=X+D(2D^{-1}\bmod3)-1\),
  \(T=2X+m\). Use \(p=5,7\), raw and screened
  orientations, \((k,a,n)=(0,0,1),(1,0,4),(1,1,3)\).
  Find prime singletons by direct small primality.
  Require both crossed entries to vanish on all
  retained pairs and both representations of
  the degrees to agree. Verify all four binary
  orientations by explicit CRT, including every
  class at the auxiliary primes. Keep examples
  with a nonzero carry or revise the small
  counter-control transparently. Use one low-priority
  thread. No test of production powers.

Before replay change the first two heights to
19 and 20. The largest toy labels can exceed
the centered proof window at 17. Also test a
prime-researcher's proposed improvement using
only modulus \(p\) even on the raw answers.
Sample random unordered pairs and lifts, join
two good orientations if either crossed answer
is nonzero, and bound the expected number of
edges by averaging over all inputs. Target a
loss of at most 100 bits relative to the prime-only
orientation count. Check the necessary square
divisibility on every crossed extra mark. Check
the residue law directly at 5 and 7, and verify
the independent-set estimate on every graph
through five vertices.

The first replay found every required orientation
at 19 and 20 but exhausted its 200 seeds on a fresh
height with only the least low representative.
Allow all low lifts of the translation within the
same 12-bit range. At a singleton, varying the
stride creates no additional first labels. Keep
the same seeds, bands and required four orientations.

## A single prefix, including its actual pair of degrees

Assume Dirichlet GRH. Fix any \(R=2^k,\ 0\le k\le24\),
\(0\le a<R\) and \(1\le n\le 2^{22}\) from the
[grid](quadratic_line_radius_strip_singular_cube_grid.md).
There is an identity submatrix in the actual
two-degree table
\[
 (A,M)\longmapsto [q^A]E(q)^7/(1+q^M),\quad
 A=(C+mu+iS-7)/24,\quad M=RS/24,\quad
 i=a+(n-1)R .
\]
Rows are the low **224,846,492 bits of both degrees**,
columns their remaining bits. Every cell used is a
legal query at the same fixed \(a,R,n\). The diagonal
has exactly one genuine prime and no other mark.
The following exponents \(b\) give strict lower
bounds \(2^b\) on rank, over any field for the
table of binary outputs.

| Table cut | Raw parity | Prime parity or gcd-screened parity |
| --- | ---: | ---: |
| Low 83,048,500 bits of each of \(u,b_{\rm stride}\) | 3,189,905 | 3,189,975 |
| Low 224,846,492 bits of \(A,M\) | 2,249,905 | 2,249,975 |

The input cut can recover two more exponent bits
because no carry restriction is needed. Both the
translation and the stride vary here. On the
screened table the answer is set to zero whenever
\(\gcd(C+mu,S)>1\). An implementation computing
the gcd separately and evaluating only accepted
inputs need not represent such zeros with its
coefficient algorithm. The fixed-stride question
for one screened prefix remains open.

### Enough good diagonal cells

Write \(b\) for the stride draw hereafter. With the
notation of the [grid bound](quadratic_line_radius_strip_singular_cube_grid.md)
and its worst height \(k=24\), the clean singleton
event has probability at least
\[
 \rho_n=n\ell-n(n-1)(h^2+\epsilon)-ne .
\]
Indeed \([K=1]\ge K-K(K-1)\) for the prime count.
A single prime ensures \(\gcd(C+mu,S)=1\), since a
common prime divisor would divide \(S/m<X\).
The lower bound is concave in \(n\). Its endpoint
values exceed .000000134040774 and .24613014593850.
Thus \(\rho_n>1.01\cdot2^{-23}\) throughout.
No independence of the labels is used.

Write each input as \(x=x_l+2^f x_m+2^c x_h\)
with \(f\) low bits, \(c-f\) middle bits and the
remaining high bits. Choose both middle blocks
uniformly and hold them fixed in a whole matrix.
The low and high pairs have four independent
coordinate lengths before any residue conditions.
Use these choices.

| \(c\) | \(f\) | Number \(s\) of auxiliary primes | Upper bound on \(\log_2 P\), \(P=\prod p\) |
| ---: | ---: | ---: | ---: |
| 83,048,500 | 83,048,500 | 3,190,000 | 83,035,700 |
| 107,335,550 | 58,761,300 | 2,250,000 | 58,500,000 |

Take the first \(s\) primes above \(Y=2^{25}\).
The [wheel count](quadratic_line_radius_strip_singular_one_word.py)
is \(\pi(Y)=2063689\). By
[Rosser–Schoenfeld](https://doi.org/10.1215/ijm/1255631807)
at \(x=18.72(2063689+j)<2^{27}\) we have
\(\pi(x)>x/\log x>2063689+j\). The geometric
mean of the chosen primes is bounded by their
arithmetic mean, at most \(18.72(2063689+(s+1)/2)\).
The [replay](quadratic_line_radius_strip_singular_cube_cross.py)
checks this is below \(2^{26.03}\) and \(2^{26}\),
respectively. All four lengths exceed \(2^{100}P\).
Also \(J=2^{166098000}, B=2^{166097000}\) each
exceed \(2^{200}P^2\).

### Switching both components

For a fixed middle band write
\[
 L=(C+mu_l,T+mb_l),\qquad
 H=m(2^f u_m+2^c u_h,2^f b_m+2^c b_h).
\]
Then \(L+H=(N_0,S)\). At each auxiliary prime
independently choose two independent uniform
vectors \(x_p,y_p\) modulo \(p\), including ties.
For each of \(2^s\) orientations, assign one vector
to \(L\), the other to \(-H\), reversing the order
according to its bit. Choose uniform independent
lifts in the permitted four coordinate intervals.
All coefficients of the unknowns are units, so
each assignment specifies one class modulo \(P\)
per coordinate. Let \(\delta=2^{-100}\). With
the random bands included, each individual full
input has probability at least
\((1+\delta)^{-4}/(JB)\) for any fixed orientation.
This follows by bounding each class size by its
mean times \(1+\delta\). The expected number \(V\)
of clean orientations therefore exceeds \(2^{s-23}\).

A crossed cell takes the low input from one
orientation and the high input from another. At
every differing bit \(p\), the resulting \(L\)
equals \(-H\bmod p\). Thus **every label in that
entire grid is a multiple of \(p\)**. Both crosses
are zero for prime parity and for screened parity.
Choosing a realization with at least the expected
number of clean orientations proves the screened
bound before the degree carry charge. Repeated
rows or columns are impossible among retained
orientations because a crossed zero would equal a
diagonal one.

A direct variant for raw Euler parity works with
\(p^2\) instead. Use \(L\) and \((p\eta_p,0)-H\)
as the two vectors, with \(\eta_p\) a nonsquare
modulo \(p\). Then every crossed label is
\(p\eta_p\bmod p^2\). A mark requires exactly one
odd prime valuation, so valuation one at \(p\)
would force the label to be \(p\) times a square.
This is impossible by the chosen residue. The
second cut allows 1,125,000 squared primes this way,
enough for the original raw prediction.

### Removing conflicts at single-prime precision

A prime-researcher supplied a stronger argument
using the original single powers. Connect two
clean orientations if either crossed cell has a
mark anywhere in the requested prefix. Take a
fixed ordered pair differing on \(D\ne\varnothing\),
and put \(P_D=\prod_{p\in D}p\). For each prime
outside \(D\), the low and high residue vectors
of the cross are independent. Inside \(D\) they
match after negation. Hence there are
\(P^4/P_D^2\) equiprobable assignments of these
residues. Bounding each class size from below
and averaging over the common random bands gives
a pointwise probability at most
\[
 \frac{P_D^2}{JB(1-\delta)^4}
   [P_D\mid N_0,\ P_D\mid S]
\]
for each complete crossed input.

If a slot \(j\) is marked then for some \(p\in D\)
we have \(P_D^2/p\mid N_j\), since at most one
prime divisor has odd valuation. At most
\((B/P_D+1)(Jp/P_D^2+1)\) full inputs satisfy
\(P_D\mid S\) and this divisibility. Count the
stride first, then the translation. Multiplying
by the pointwise cap gives at most \(2p/P_D\).
There is no need for independence of second
digits. The sum of this bound over possible
difference sets and choices of \(p\) is at most
\[
 2\sum_{d=1}^s\binom sd dY^{1-d}
 =2s(1+1/Y)^{s-1}<4s.
\]
A union bound over \(n\) slots and all ordered
pairs bounds the expected number of undirected
edges \(E_*\) by \(4ns2^s\). This even counts
conflicts with unsuccessful diagonals.

A graph on \(V\) vertices has an independent set
of size at least \(V^2/(V+2E_*)\), by taking
vertices first among their neighbors in a random
ordering and applying Cauchy–Schwarz. Use zero
when empty. Another Cauchy–Schwarz over the draws
shows that some choice has an independent set of
size at least
\[
 \frac{(\mathbb E V)^2}{\mathbb E(V+2E_*)}
 >\frac{2^{s-46}}{1+8ns}>2^{s-93}.
\]
Here \(1+8ns<2^{47}\). All its crosses have zero
marks, including composite marks. The same minor
survives any further removal of marked composites
that retains every prime.

### Actual Euler degree bits

Use the second cut. Let \(W=m/24=2^{117510942}P_{25}\),
where the [wheel product](quadratic_line_radius_strip_ternary_line.md)
satisfies \(P_{25}<2^{48574161}\). The two degree
increments from the low variables are
\[
          W(u_l+i b_l),\qquad RW b_l .
\]
Both lie below \(2^{117510942+c}\) since
\(i<2^{46},\ f+48574161+47<c\). The high
increments are multiples of this power of two.
The other terms are constant throughout the
matrix. Each degree can therefore incur just one
carry from the low increment. Retain the largest
of the four joint carry classes, keeping at least
one quarter of the diagonal. In every retained
cross the low degrees follow the row alone and
the high degrees follow the column alone. This
proves the claimed rank bounds at the literal
Euler addresses. Distinct inputs remain distinct
because \(M\) determines the stride and \(A\)
then determines the translation.

## Interpretation and checks

Any exact separated expression
\(\sum_j g_j(A_{\rm low},M_{\rm low})
h_j(A_{\rm high},M_{\rm high})\) needs at least
the rank in terms. Explicitly reading even one bit
per term at 320 decimal GB/s would take more than
\(2^{2249838}\) years for the raw table. This retires
explicit enumeration at that cut. The rank theorem
permits nonlinear algorithms, input-specific
simplifications and approximate evaluation with
a quantified error budget. The crossed inputs can
be rare under the original sampling law.

The same screened argument applies to any binary
decision of density \(\rho\) that always returns
zero when the common gcd exceeds one. In particular,
a verified success bit, averaged over schedules
with probability at least half, has a fixed choice
of schedule and coins with density at least half.
Its full two-input table then needs more than
\(2^{s-2}\) rank at the first cut. This does not
price an on-demand gcd or a single scalar. The
[one-year allowance](quadratic_line_radius_strip_singular_cube_grid.md)
still leaves 15,576,637–17,646,626 seconds for
acquisition and decoding on the primary schedule.

The finite checks covered all 1,099 graphs through
five vertices, 3,494 crossed residue pairs and
1,548 divisible labels, including 172 marks.
With both middle bands equal to one, the final
toy replay produced 24 four-orientation minors,
384 cells and 1,024 label visits. All 96 diagonal
positions were retained, each with one prime
and no other mark. The carry was nonzero in
256 cells. Every recombination of low and high
degrees matched the corresponding literal degrees.
The height-21 and 23 sample was reused after the
initial lift failure, so these are algebraic checks
without a held-out success estimate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_cube_cross.py
~~~

The first and final low-priority M4 runs used
.16 and .14 CPU seconds, .25 and .16 wall seconds,
with peak RSS 33,767,424 bytes. No production
powers, accelerators, cloud or fitting.
