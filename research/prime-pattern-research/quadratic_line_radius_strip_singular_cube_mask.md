# A single section circuit and a rectangular Euler table

## Protocol · 2026-12-19

For the [five-parameter cube](quadratic_line_radius_strip_singular_cancel_cube.md)
try contracting the product at the actual sampled
addresses. Compare the following costs separately.

* Use binary sections to consume one binomial per
  step. Predict that each low residue still has its
  own remaining shift, except on the zero-direction
  draw. Compare a single streamed shift recurrence
  and its address increments with a direct Euler sum.
* Split each of the first three random direction
  parameters by \(1+2^{jt}\) for \(j=2,3,4\). The
  diagonal is the original cube. Bound the rank of
  the **actual** Euler matrix on the two resulting
  sets of addresses under the same Dirichlet GRH.
  Target at least 1.5 million over the binary field
  with probability above .95.
* For an alternative sum of separable probes whose
  error support is fixed given the remainders, predict
  probability above .065 of a wrong scalar whenever the
  number of altered cells is between \(L/16\) and \(5L/4\).
  Debit extra composite marks using the original exact
  prime marker.
* At \(t=3,4\) and fresh \(t=5\), test every direction
  split on fixed miniature draws including zero
  quotients. Verify all low residues through every
  section, all diagonal weights and the binary rank
  inequality on the full toy Euler tables. Enumerate
  every binary matrix of dimensions \(2\times3\) and
  \(3\times3\) and every subset of the three-cube for
  the rank and energy checks. Count dependent pairs
  of row and column collision events independently
  at \(t=2,3\). Reject any failed identity. Use only
  one low-priority thread and tiny local inputs.

Before running, also allow the success criterion to
change the requested scalar by removing a fixed suffix
of the vertices and recomputing the prime guarantee.
Test \(11/16,45/64,91/128,23/32,3/4\) of the 23-bit
cube and find the adjacent half crossing up to \(3/4\)
by a monotone search. Count quartet types by a bounded
digit calculation, comparing every prefix through four
dimensions to direct affine flats. Check all abbreviated
masks on the toy draws. Use the lower field order
\(2^{23}+1\), charging even its exceptional pair debit.

## A shorter request

The first prefix passing half in the certificate below
has **5,959,925 vertices**, 28.9522% fewer visits.
The margin is only \(2.28\cdot10^{-9}\). Retaining three
quarters gives a simpler product and a .01191 margin.
Both bounds assume Dirichlet GRH and correct acquisition
of the requested scalar. Acquisition time is open.

Use the [cube's wheel and height](quadratic_line_radius_strip_singular_cancel_cube.md)
\(C,m,W,c,h\) and its five independent integers
\(u,X_2,\ldots,X_5\) uniform on \([0,J)\),
\(J=2^{166098000}\). Set \(t=23,\ L=2^t,\ R=L+1,\ Q=LR\).
For \(v=\sum_i v_i2^i\), put
\[
 F_j(v)=\sum_i v_i2^{ji},\qquad
 d_i=2^i+Q\sum_{j=2}^5 X_j2^{ji},\qquad
 b_v=\sum_i v_i d_i.
\]
The projected Euler series has coefficients
\(G_k=[q^{c+kW}]E(q)^7\). At \(k=h+u+b_v\)
this is the mark \(\tau(C+m(u+b_v))/2\bmod 2\).
Use the [degree-46 element](quadratic_line_radius_strip_singular_cancel_projection.md)
\(\alpha\) of order \(R\).
For any \(1\le n\le L\) request
\[
 [z^{h+u+b_{n-1}}]G(z)P_n(z),\qquad
 P_n(z)=\sum_{v<n}\alpha^{n-1-v}z^{b_{n-1}-b_v}.
\]
By binary complementation and splitting at the highest bit,
\[
 \begin{aligned}
 P_{2^k}&=\prod_{i<k}(1+\alpha^{2^i}z^{d_i}),\\
 P_{2^k+s}&=P_s+\alpha^s z^{b_{2^k+s-1}-b_{2^k-1}}P_{2^k},
                 \qquad 0<s<2^k.
 \end{aligned}
\]
All shifts are nonnegative since each \(d_i\) exceeds
the sum of its predecessors. The number of products is
the bit count of \(n\), sharing one chain of prefixes.
For \(n=3L/4\) the result is \(P_{2^{21}}\) times
\[
    1+\alpha^{2^{21}}z^{d_{22}-d_{21}}
        +\alpha^{2^{22}}z^{d_{22}} .
\]

### The prefix certificate

Write \(\ell,H_2,L_4,H_5,e\) for the
[joint bounds and false-mark rate](quadratic_line_radius_strip_singular_cancel_cube.md).
Each retained label passes exactly the same sieve.
Keep the original policy of crediting one or two primes,
returning one address, and paying for a proof and replay.
Each tag has at most two cubic companions, so at most
\(n\) pairs incur the ambiguity debit.
For an independent quartet in the prefix count \(s\)
vertices in its **ambient full-cube affine span**.
Write \(Q_s(n)\) for the number of such quartets.
At most \(n-4\) retained vertices lie outside a given span.
The original convex minorant with \(j=0\) and
\(f_*(s)=12/((s-1)(s-2))\) therefore gives
\[
 B_n=n\ell-\binom n2H_2-n(e+H_2)
 +\sum_{s=4,5,6,8}Q_s(n) f_*(s)
         \left[L_4-\frac{2}{s}(n-4)H_5\right].
\]
Up to \(a=3L/4\) every bracket is positive.
Adding one vertex reduces credit for old quartets
by at most \(\binom a4 H_5\), since \(2f_*(s)/s\le1\).
The replay checks
\(\ell-aH_2-e-\binom a4 H_5>0\), so bisection finds
the first crossing for this particular bound.

For each of the 128 subsets of the seven nonconstant
bit-column types up to complement, count ordered
quadruples allowing constants and only those types.
Read \(n-1\) from the high bit down. A four-bit state
records which rows still tie the bound. At a zero digit
force the tied rows to zero. At a one digit intersect
the state with the chosen column. Sum terminal counts,
invert on the subset lattice to get exact sets of
types, and divide each retained total by 24.
The [ambient census](quadratic_line_radius_strip_singular_cancel_cube.md)
classifies a set by its numbers of singleton and
balanced types. Four singletons, or three balanced
types with any singleton, give \(s=4\). Of the remaining
sets, five types give \(s=5\), four give \(s=6\),
and three give \(s=8\) except for two singleton types
and their joint partition, which are dependent.
Fewer than three types cannot be independent.

| Prefix | Vertices | \(B_n\), rounded |
| ---: | ---: | ---: |
| \(11/16\) | 5,767,168 | .492355798225 |
| \(45/64\) | 5,898,240 | .497611031778 |
| Last below | 5,959,924 | .499999963994 |
| First above | 5,959,925 | .500000002284 |
| \(91/128\) | 5,963,776 | .500147350445 |
| \(23/32\) | 6,029,312 | .502622736043 |
| \(3/4\) | 6,291,456 | .511916129490 |

The largest sum of three distinct powers of two
strictly below \(3L/4\) is \(11L/16\). For this size
even granting every quartet the clean credit gives
less than .493 by inserting \(\binom n4\) for \(Q_4\)
and zero for the other counts in \(B_n\).

## Binary sections retain every residue

For the full product let \(A=h+u+b_{L-1}\), and let
\(\Lambda_b\) select coefficients indexed by \(2k+b\),
placing them at \(k\). Start with \(U_0=G\).
At step \(i\), \(\delta_i=d_i/2^i\) is odd, and all
later scaled directions are even. For
\(\eta=\operatorname{bit}_i A\) update
\[
 U_{i+1}=\Lambda_\eta U_i+
 \alpha^{2^i}z^{(\delta_i-1)/2+1-\eta}\Lambda_{1-\eta}U_i.
\]
This consumes one binomial, leaving target
\(\lfloor A/2^{i+1}\rfloor\). After \(k\) steps the term
for each \(v<2^k\) is the section of \(G\) at residue
\((A-b_v)\bmod 2^k\), with weight \(\alpha^v\) and shift
\[
 \left\lfloor A/2^k\right\rfloor
 -\left\lfloor(A-b_v)/2^k\right\rfloor
 =\frac{b_v-v}{2^k}+[v>A\bmod2^k].
\]
Every residue occurs once. If any \(X_j>0\) then
\(b_v-v\) increases strictly, so all shifts are distinct.
The exceptional event has probability \(J^{-4}\).
Consequently the matrix of coefficients indexed by
residue and occupied shift is a weighted permutation
of rank \(2^k\). A formula valid for arbitrary \(G\)
that sums common residue mixtures times separate
shift filters needs at least \(2^k\) such components.
The recursion itself only has 23 steps.

## A rank bound using the actual Euler inputs

For \(j=2,3,4\) write \(X_j=(1+2^{jt})Z_j+\rho_j\)
by Euclidean division. Condition on the three
remainders and \(X_5\). Split the offsets as
\[
 A_v=v+Q\left(\sum_{j=2}^4(Z_j+\rho_j)F_j(v)+X_5 F_5(v)\right),
 \qquad B_w=Q\sum_{j=2}^4 2^{jt}Z_j F_j(w).
\]
Then \(A_v+B_v=b_v\) and \(A_v+B_w\le b_{L-1}\).
The marked table \(M_{vw}=G_{h+u+A_v+B_w}\)
has the desired inputs on its diagonal. If any
\(Z_j>0\), all cells have distinct addresses by the
row residues and strict increase along each row.
The coefficients of \(Z_j\) are **exactly**
\(QF_j(v+2^tw)\). This gives the cube geometry in 46
coordinates for the row-column pairs.

Each \(Z_j\) is conditionally independent and uniform
on an interval of length greater than \(J/2^{94}\).
For \(k\le4\) affinely independent cells the cube's
greedy determinant argument applies with the first
\(k-1\) direction variables and \(u\), conditioning on
any unused quotients. Entries are below \(2^{229}\)
since \(Q<2^{48}\) and \(\sum_{i<46}2^{4i}<2^{181}\).
Determinants and cofactors are below \(2^{692}\)
by expansion with at most three scaled columns.
At most 28 prime divisors can exceed \(Y=2^{25}\).
With the original tile side \(2^{166096800}|\det|\),
the relative boundary cost is below \(2^{-390}\)
since \(166096800+692+10+390<166098000-94\).
The [same endpoint estimate](quadratic_line_radius_strip_grh.md)
and translation column give, for \(2\le k\le4\),
\[
 L'_k=(1-28k/Y)\ell^k-2^{-240},\qquad
 H'_k=(1+1/Y)^{28k}h_1^k+2^{-240}.
\]
Here \(h_1\) is the original one-label prime upper
bound. The single-label bounds and \(e\) still follow
by varying \(u\) alone.

### From collisions to rank

For a nonzero binary matrix write \(E\) for its number
of ones, \(r_i,d_j\) for its row and column counts, and
\(C_2=\sum_i\binom{r_i}2+\sum_j\binom{d_j}2\).
Over any field,
\[
 \operatorname{rank}\ \ge\sum_{ij:\,M_{ij}=1}\frac1{r_i d_j}
             \ \ge\ \frac{E^3}{(E+C_2)^2}.
\]
Permute rows uniformly. Each nonempty column picks
its first occupied row. The distinct leading rows
give independent columns. Weight each choice of row
\(i\) by \(1/r_i\), so total weight there is at most
one. Taking expectations proves the first inequality.
For the second use \(r_id_j\le((r_i+d_j)/2)^2\) and
Jensen's inequality on the occupied entries.

Apply this first to the prime indicator table.
Let \(P=L^2,\ T=P(L-1)\) count cells and possible
collisions. Distinct triples are affinely independent.
Four distinct dependent cube points are a parallelogram
by projecting their affine plane to two independent
coordinates. The number of ordered disjoint pairs of
collision events with a dependent union is
\[
 D_2=12L(6^t-2L^2+L)/8 + L(L-1)(6^t-L^2).
\]
In one row or column each parallelogram gives six
ordered pairings. Its count is the ordered equal-sum
count \(6^t\) less \(2L^2-L\) trivial solutions,
divided by eight. Across distinct parallel rows or
columns the two differences must agree up to sign.
At support size \(j\) there are \(\binom tj2^{j-1}\)
directions with \(2^{t-j}\) pairs each. Summing the
squares gives \((6^t-L^2)/2\). A row and a column
forming a parallelogram have to meet at a selected
cell, by projecting the parallelogram to each axis.
At most \(4(L-1)T\) ordered event pairs share a cell.
It follows that
\[
 \begin{aligned}
 V_E&\le Ph_1+P(P-1)H'_2-(P\ell)^2,\\
 V_{C_2}&\le TH'_2+T(T-1)H'_4+
       [4(L-1)T+D_2]H'_3-(TL'_2)^2 .
 \end{aligned}
\]
Chebyshev bounds the failures of \(E\ge .96P\ell\)
and \(C_2\le1.2TH'_2\). Markov charges at most \(Pe/1000\)
for more than 1,000 extra composite entries. Each
entry can lower rank by at most one. With probability
**above .96864**, the marked table has binary rank
**at least 1,563,837**. This bounds the number of
separable terms needed to reconstruct the table.
The weighted diagonal alone may admit a cheaper method.

### Sparse changes to the requested scalar

Consider altered weights fixed given the remainders
and \(X_5\), differing from the desired diagonal
weights on \(s\) cells. A sum of \(r\) separable weight
matrices differs on at least \(L-r\) cells by rank
subadditivity. On exactly one prime among the changed
cells and zero extra marks there, the scalar changes.
For \(K\) primes there, use
\[
 [K=1]\ge K-2\binom K2+3\binom K3-4\binom K4.
\]
At most \(s^{11/4}/8\) quartets are dependent. Indeed
the number of ordered equal-sum quadruples on a cube
subset \(S\) satisfies \(\mathcal E(S)\le |S|^p\) for
\(p=11/4\). Split on one bit into \(A,B\). By
Cauchy–Schwarz on the equal-difference counts,
\(\mathcal E(S)\le\mathcal E(A)+\mathcal E(B)+
4\sqrt{\mathcal E(A)\mathcal E(B)}\).
For \(a=|A|,\ b=|B|\) the induction follows from
\[
 (a+b)^p-a^p-b^p
 =p(p-1)\int_0^a\int_0^b(x+y)^{p-2}\,dy\,dx
 \ge \frac{4(p-1)2^{p-2}}p(ab)^{p/2}
 \ge4(ab)^{p/2}.
\]
Each dependent quartet contributes eight ordered
solutions. Its prime probability is bounded by
the rate on any three of its cells. Thus the chance
of a wrong scalar is at least
\[
 s\ell-2\binom s2H'_2+3\binom s3L'_3-4\binom s4H'_4
       -s^{11/4}H'_3/2-se .
\]
For \(L/16\le s\le5L/4\), \(x=s\ell\in(.07,1.41)\)
and \(s^{1/4}>26\). The replay bounds this expression
below by \(x-1.0001x^2+.480x^3-.1667x^4-10^{-7}\).
It is concave on the interval, with endpoint values
.065260047533 and .108358483613. The error exceeds
the original .05515 surplus for a direct union-bound
debit. A decoder may still succeed on changed scalars.
The prefix calculation above recomputes success for
its own target. Dense changes and weights selected
using the hidden quotients or translation remain open.

## Costs and checks

Given the marks, the polynomial-basis update
\(w\gets\alpha w+G_{h+u+b_v}\) uses four binary XORs
per visit with free wiring. The carry feeds bits
43, 23, 3 and 0, with the new mark entering at zero.
The first crossing costs 23,839,700 XORs. Precompute
\(d_k-\sum_{i<k}d_i\), then add one such increment
per address transition with \(k=v_2(v+1)\).
The five input integers occupy 103,811,250 bytes.
At 1 ms per visit rounded to an even count, reserving
75 days for setup, retries, lookup and other overhead,
and 84.69–108.65 modeled T4 days for the deterministic
proof and independent replay, **15,662,953–17,732,941
seconds** remain for all other work. Shortening saves
about 2,429 modeled seconds at that visit rate.
The first projected degree is still at least
\(2^{166107699}\). Expanding the rectangular table
would require 8 TiB bit-packed and about 2,230 years
at 1 ms per cell. Rank alone gives no time estimate
for direct acquisition of the scalar. The next test
is a contraction using the arithmetic of \(G\) that
evaluates only the weighted diagonal.

The [replay](quadratic_line_radius_strip_singular_cube_mask.py)
matched direct integer rank enumeration on all 24
prefixes in dimensions three and four and the original
census on the full 23-cube. All 576 binary matrix
checks and 256 energy checks passed. Independent
enumeration found 288 and 9,664 dependent disjoint
collision pairs in dimensions two and three.
The toy wheel uses \(m=15D,\ D=2^a\) and
\(C=8m+D(2D^{-1}\bmod15)-1\). Four deterministic
draws per dimension exercise zero and nonzero quotients.
All 224 prefix masks and all section identities passed.
Binary elimination agreed with FLINT on every table.

| \(a,t\) | Distinct cells summed over draws | Prefixes | Largest rank |
| ---: | ---: | ---: | ---: |
| 19, 3 | 144 | 32 | 7 |
| 23, 4 | 544 | 64 | 11 |
| 29, 5 | 2,112 | 128 | 26 |

These are finite identity checks with a fresh final
height. The threshold calculation optimizes a proved
inequality over fixed prefixes. It uses no observed
prime labels, training, fitted ranking or inference.
Independent validation of the production certificate
and a timed acquisition algorithm remain outstanding.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_cube_mask.py
~~~

One low-priority local M4 run took 2.50 CPU seconds,
2.73 wall seconds and 45,694,976 bytes peak RSS.
Production powers, GPU and cloud consumption were zero.
