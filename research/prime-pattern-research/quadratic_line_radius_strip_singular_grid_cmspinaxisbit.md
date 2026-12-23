# One prime in the signed parity count

## Protocol · 2026-12-19

In the [covering expansion](quadratic_line_radius_strip_singular_grid_cmspinimbalance.md)
the constant term after imposing a single odd-prime test
counts all words satisfying that test modulo two. Consider
the two events \(p\mid c\) and \(p\mid N\), where \(c\)
is the content and \(N=2^{2K+3}-z^2\). Use the [product
of antipodal shells](quadratic_line_radius_strip_singular_grid_cmspinwalk.md)
to test the possibility of eventual zero for each event,
the full seed vector and the pure-axis input under the sum
of the two permutation matrices over the binary field.
Distinguish forward and backward action. For the two events
also price the coefficient at zero and every other low
log residue \(Y=y\bmod2^m,\ z=5^Y\), conditional on
neither a supplied word nor its history.

First use \(p=7,17,23\), then 31 and 41. Include the
actual height \(K=166490646\). Test periods and transients
directly at seven and use certified finite recurrences for
longer runs. Check both local tests against independent
integer folds on short signed words through length twelve,
including all 16 low residues. As controls compare a seed
at the axis, interchanging the two events and imposing
independent signs at the different primes. Test the first
two or three primes jointly if an economical recurrence
permits it. Price extension in the depth and number of
primes before any scale-up. Reject each exact claim on one
discrepancy. These counts precede any additional factor
exclusions or primitive selection. Use one low-priority
local thread and small integers.

### Lift after the empty-cover pilot

The forward axis vanishes in one step. The seed at seven
has polynomial \(T^3(T+1)^2\) and the full sum of shell
permutations has polynomial \(T^5(T+1)^2\). Verify all
five full annihilators directly on basis vectors. For log
depth \(m\), the last \(m\) signs determine the next log
increment once one initial sign has been supplied. Predict
that a full shell polynomial \(f\) lifts to the annihilator
\((T^m f(T))^{2^m}\) for all low-address histograms over
the binary field. Use Frobenius to sample only one congruence
class of exponents for \(K\). Test that at seven all states
have eventual period dividing \(2^{m+1}\), measure exact
periods and transients through \(m=6\). Check separate low
projections of the high output against runs at smaller \(m\).
Test the other primes through \(m=4\). At the pair 7 and
17 first attempt just the empty cover by a seed recurrence.
Require exact propagation using the same sign at both primes.
Check short samples against spin and the effect of imposing
the product of the separate parities instead.

### After the lifted runs

At seven the complete states showed periods \(2^{m+1}\)
through \(m=6\). Test the sharper prediction that **each**
of the content-axis and trial histograms alone attains
that period for every \(m\ge1\). With \(t=X+1\), on the
eventually invertible part of the operator test the first
coefficient of \((M^2+I)/t\). The increment at order one
remembers only the preceding sign. Check the reduction to
the shell by an explicit change of weights and compare the
first discrepancy for every ordered pair of cyclic heights
through \(m=6\). Include the rank of that invertible part
and price whether the corresponding recurrence can already
apply at the requested depth. Test period collapse on
adding the two histograms.

## The unweighted binary walk

Use the [tree](quadratic_line_radius_strip_singular_grid_cmfivebranch.md)
in the coordinate order \((u,v,z)\). At each active odd
prime, dividing coordinates by their first nonzero entry
represents the antipodal quotient. Indeed the normalized
norm is eight, so the only remaining scalar ambiguity is
a sign. The seed is \((-1,-1,1)\). Use the two permutation
matrices \(P_+,P_-\) on point columns and \(A=P_++P_-\)
over \(\mathbb F_2\). The forward axis input is killed by
\(A\) at once, since both transitions agree there. The
backward axis indicator is a different calculation.

In the table hexadecimal bit \(i\) denotes coefficient \(T^i\).
The seed polynomial is the first dependence of successive
point vectors. The full polynomials \(f\) were found by
combining cyclic subspaces and verified by matrix evaluation
on **every** basis vector. Only annihilation is needed.

| \(p\) | Points | Seed polynomial | Full annihilator \(f\) |
|---:|---:|---:|---:|
| 7 | 28 | 28 | a0 |
| 17 | 136 | 13998a | 4e6628 |
| 23 | 276 | fe962a120 | 1fd2c54240 |
| 31 | 465 | a5b8672fa0000 | 14b70ce5f40000 |
| 41 | 861 | 2902761284ce25c8a69bc9afda | 11a175cb12fed65d479e9de2164 |

At seven the seed polynomial is \(T^3(T+1)^2\), so the
forward seed has preperiod three and period two. Both
backward events have polynomial \(T^4(T+1)^2\). The axis
count is odd exactly at odd heights \(K\ge3\), while
the divisibility count is odd exactly for \(K<3\) or even
\(K\). This follows by checking the first five steps.
In particular at the production height **removing just
multiples of seven from ordinary words leaves an odd
total**. Its root-of-unity sum has order zero for every
power-of-two character, by reducing at \(\xi=1\) in
characteristic two. The ordinary order \(K\) before
selection cannot be carried across that one trial test.
The joint primitive parity uses both final signs and has
its own [cancellation](quadratic_line_radius_strip_singular_grid_cmspintrialjoin.md).

## Lifting all log digits through depth \(m\)

Set \(Q=2^m\), \(X=1+t\) in
\(R=\mathbb F_2[t]/t^Q=\mathbb F_2[X]/(X^Q-1)\).
Keep the last \(m\) signs as memory after \(m+1\) actual
steps. Weight each later step by \(X^{Y'-Y}\). The
[ratio contraction](quadratic_line_radius_strip_singular_grid_cmspinprefix.md)
makes this increment independent of signs before the
memory, because a positive-height state precedes it.
In the resulting operator \(M\) retain the shell, the
memory, and one polynomial per cell. The coefficient at
\(X^y\) after summing memory counts the required residue.

At \(t=0\), forgetting memory intertwines \(M_0\) with \(A\).
The kernel of this forgetting map is killed by \(M_0^m\):
after \(m\) equal future letters the memories agree and
their signs have the same action on the shell. Therefore
\(M_0^m f(M_0)=0\). Lifting one zero in each entry to an
element of \(tR\) and taking a matrix power gives
\[
                (M^m f(M))^Q=0.                              \tag{1}
\]
For the desired \(K=m+1+aQ+b,\ 0\le b<Q\), compute
\(g(T)=T^a\bmod T^m f(T)\) in the binary field. Equation
(1) and Frobenius give \(M^{K-m-1}=M^b g(M^Q)\).
Thus only a single residue class of sampled heights enters
the final XOR. The replay still propagates through the
intervening states to obtain them. This calculation uses
a bounded number of steps in \(K\) after binary powering
of a polynomial of degree \(m+\deg f\).

## Exact eventual period at seven

At every \(m\ge1\) the **axis and trial histograms separately**
have exact eventual period \(2Q\). More precisely, for
\(K,K'\ge m+1+(m+5)Q\) with different residues modulo \(2Q\),
let \(L=|K'-K|\) and \(F_K\) denote either polynomial output.
Then
\[
  \operatorname{ord}_t(F_{K'}+F_K)=
  \begin{cases}
     0 & L\ \text{odd},\\
     2^{v_2(L)-1} & L\ \text{even}.
  \end{cases}                                                 \tag{2}
\]

Indeed at seven \(f=T^5(T+1)^2\). The coprime factors in
(1) split the module into a nilpotent part killed by
\(M^{(m+5)Q}\) and a stable part \(W\) on which \(M^{2Q}=I\).
Both summands are free over the local ring \(R\). Write
\(\phi\) for summation over the memory and \(\Pi=A^6\).
Modulo \(t\), \(\phi\) identifies the stable part with
\({\rm im}\,\Pi\). The map is onto this image by surjectivity
before projection and is injective there by the nilpotence
of its kernel. The rank is six from the basis check.

Use a diagonal change of units multiplying each memory
component by \(X^{b_{\rm last}}\), where \(b=0,1\)
represents the plus or minus sign. At the steps after
warmup the log increment has parity \(1+b_{\rm last}\),
so in the changed basis it has parity \(1+b_{\rm new}\).
Denote the changed operator by \(M\) again. Then
\[
            \phi M=(A+tB)\phi\bmod t^2,\qquad B=P_+ .
\]
On \(W\), \(M^2+I=tD\) for some matrix \(D\).
Applying \(\Pi\phi\) before reading the first-order
coefficient kills \((A^2+I)\phi\) exactly. The action
of \(D\bmod t\) under the identification is therefore
\[
                     D_0=\Pi(AB+BA)|_{{\rm im}\,\Pi}.
\]
In the [replay's point order](quadratic_line_radius_strip_singular_grid_cmspinaxisbit.py)
the two projected seeds at even and odd heights are
\(6c0780,7f80\) in hexadecimal. Applying \(D_0\) gives
\(c6c6786,1e07fe0\), respectively, and \(D_0\) interchanges
these last two states. Each has both output bits one.

For \(L=2^a d,\ d\) odd and \(a\ge1\), the first candidate
term of \(M^L+I\) on \(W\) is
\(t^{2^{a-1}}D^{2^{a-1}}\) by the binary power identity.
The two-state check makes that term nonzero after either
output. Undoing the diagonal change preserves the leading
term. For odd \(L\) use the alternating unweighted counts.
This proves (2), including distinct outputs for every
residue of the eventual cycle. Independent paper review
checked the projection and the first-order argument.

Adding the two histograms has much shorter period. By the
[one-label identity](quadratic_line_radius_strip_singular_grid_cmspinedgechar.md)
the sum is supported at exactly one label \(N=7v^2\).
Let \(u\) be the odd two-adic root of \(u^2-u+2=0\),
so \(u=3\bmod8\). The other root has valuation one.
At \(2K+1\ge m+2\) the signed trace is
\((-u)^{2K+1}\bmod 2^{m+2}\), with the sign fixed by
reduction modulo four. As \(-u=5\bmod8\),
\(\log_5(-u)\) is odd. Thus the combined histogram has
one monomial and exact period \(Q/2\).

## Production results and replay

Here \(K=166490646\). Bit \(y\) of a reported hexadecimal
value counts words at \(Y=y\bmod Q\) modulo two. These
are counts at the actual height, on short addresses.

| \(p\) | \(m\) | Axis | Trial hit | Parities after forgetting \(Y\), axis/trial |
|---:|---:|---:|---:|---:|
| 7 | 6 | 5c6787cf8f2a58af | 5c6787cf8f2a588f | 0/1 |
| 17 | 4 | 6349 | 6349 | 1/1 |
| 23 | 4 | 921 | 921 | 0/0 |
| 31 | 4 | b7fa | b7fa | 0/0 |
| 41 | 4 | 3f79 | 3f79 | 1/1 |

The first cycle heights at seven of the complete stored
states after warmup were 4, 10, 18, 35, 68 and 133 for
depths one through six. Their periods were 4 through 128
by doubling. Direct repetition and the polynomial jump
agreed throughout. All 43,176 ordered cyclic differences
at the two outputs had the predicted orders. All lower
projections agreed with separate shorter-depth runs.
The 8,188 integer folds at heights two through twelve
gave 3,836 residue comparisons against both events.
On the joint 7 and 17 shell the unweighted seed had degree
324 on 3,808 points. Both joint events were even at \(K\).
Multiplying the separate trial parities failed on three of
eleven short heights and also fails at \(K\). With just
those two prime exclusions the ordinary surviving parity
at \(K\) is \(0+1+1+0=0\) in the binary field.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinaxisbit.py
~~~

The final check took .85 M4 CPU seconds. Including the
polynomial pilots and first replay, cost **4.46 M4 CPU
seconds**, 4.68 summed wall, peak RSS 45,842,432 bytes.
The initial full-annihilator search at 31 and 41 alone
used 2.79 seconds. The direct matrix certificates avoid
repeating that search. No production trial list, GPU,
cloud or fitted model.

The main transfer uses \(nQ^2\) bits for \(n\) shell
points, with \(O((m+\deg f)Q)\) steps after warmup.
At seven the complete explicit state already exceeds
\(2^{332981246}\) bits at the lag-22 depth. The periodicity
does not compress that address, and its proved transient
bound exceeds the height there. The full primitive parity
calculation may instead drop these trial flags by the
[complete-label proof](quadratic_line_radius_strip_singular_grid_cmspintrialjoin.md).
