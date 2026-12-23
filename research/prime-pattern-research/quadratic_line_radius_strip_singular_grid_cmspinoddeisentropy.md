# How much of a fixed weighted root must cross a binary cut?

## Protocol · 2026-12-19

For the [lag-24 weighted root](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md),
split \(v\) at \(\ell=\lfloor54999925/2\rfloor\). A procedure
may use the full center and its random coins on both sides,
but communicate just one finite state from the low part to
the high part, plus the prescribed carry. Test whether 70 or
280 state bits suffice to retain the half-probability success
certificate of the weighted plan. Distinguish the number of
bits in the state from the number of states and from matrix
rank. Require a result for the fixed root, including a decoder
that sees the exact signed positions only after the vector
is acquired.

Use all split odd primes through \(X=2^{24}\). Condition
the low and high inputs on their separate transcript classes
and expose residues modulo successive \(p^2\). Charge the
relative entropy of both marginals and bad center primes.
Test both a fixed cutoff at 768 and an allocation of the
capped deficits to increasing primes. Determine the largest
integer bit allowance excluded by each of .50 and .50617259
for the latter bound. Check the coefficient ordering, CRT
width and products by deterministic outward rounding. Test
the entropy inequality on small probability vectors and the
conditional survival calculation on small residue boxes.
Reject a universal claim on one counterexample. Use only a
low-priority local CPU and a small odd-prime sieve.

## Result and scope

Even with the carry free, **355 state bits or fewer** give a
success upper bound below half. At **280 bits** the upper is
**.485528920**. These bounds apply to the success event
credited by the ten-sum plan, averaged over its original
draws. The argument does not use the proposed prime moments.

Write \(K=166490646,\ d=111490646,\ R=K-d/2,\ B=2^{20}\),
with \(C\) the odd primorial through \(B\). Draw \(u,v\)
independently and uniformly in the integer intervals
starting at zero of lengths \(2^U,2^M\), respectively,
where \(U=108648096,\ M=54999925\). Set
\[
 y=2^{d/2}(2^{R+1}-Cu),\qquad
 x_i=1+2^{d-1}(27+90v)+2^{K-25}i,\qquad
 N_i=2y^2-x_i^2 .
\]
There are \(n=126541687\) positions with \(|i|\le94906265\)
and \(i=0,2\bmod3\). Split \(v=L+2^\ell H'\) at
\(\ell=27499962\), so that \(L,H'\) are independent uniform
integers in intervals of lengths \(A=2^\ell,D=2^{M-\ell}\).
The address \((x_0-1)/4\) above its low \(d-2+\ell\) bits
is exactly \(45H'+c\), where
\[
 c=\left\lfloor\frac{27+90L}{2^{\ell+1}}\right\rfloor
       \in\{0,\ldots,44\}.
\]
Give both parties the center and all independent coins,
denoted together by \(Y\). The low party sends a state
with at most \(2^b\) values plus \(c\). Denote their pair
by \(S\). Allow unlimited computation of the answer using
only \(S,Y,H'\) on the high side.

Decode the proposed weighted vector there, choosing the
least selected index returned **before** the late strike,
or a fixed valid index if decoding fails or returns nothing.
Call it \(I\). On every credited success the vector is right,
the support is nonempty and within capacity, and the
[locator](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
therefore makes \(I\) a true member of the marked support.
The subsequent screen and proof may inspect both inputs and
choose a different index. This argument assigns no credit
to accidental recoveries from overflow or incorrect vectors.
It also applies directly, without the square exception below,
if a protocol must name a prime using \(S,Y,H'\) alone.

## A local obstruction to marking

Use the increasing list of primes \(p\le X=2^{24}\)
with \(p=\pm1\bmod8\). All are at least seven. A
[marked label](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
has \(N_i=P a^2\) for a prime \(P\). If \(a\le2^{192}\)
then \(P>2^{332981295-27-384}>X\) by the lag-24 endpoint.
Thus \(\nu_p(N_i)=1\) at even one listed prime excludes a
mark unless some position had a large square cofactor.
The [large-square bound](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
and a union bound over the original positions give a total
exception below
\[
 n(3\cdot2^{-64}+2^{-120}+28\cdot2^{-96})<2^{-35}.
\]
This avoids conditioning the square estimate on selection.

For fixed \(I,y\) with \(p\nmid y\), \(x_I^2=2y^2\bmod p\)
has two distinct simple roots. Each has \(p-1\) lifts
modulo \(p^2\) with valuation exactly one. Both the \(L\)
and \(H'\) slopes in \(x_I\) are units. The forbidden pairs
of residues are consequently a disjoint union of \(2(p-1)\)
permutation graphs on \(\mathbb Z/p^2\). For \(p\mid y\)
skip this prime. This never occurs through \(B\), and above
\(B\) its probability over \(u\) is at most \(1/p+2^{-U}\).

For two nonnegative densities \(s,t\) of mean one relative
to uniform measure and any permutation of one of them,
\[
  1-\mathbb E_{\rm unif}(st)\le
  \mathbb E_{\rm unif}(s\log s+t\log t).                  \tag{1}
\]
Indeed \(s\log s+t\log t+st-2s-2t+3\ge0\).
Minimize over \(s\) at \(e^{1-t}\). The remainder is
convex since \(1/t-e^{1-t}\ge0\) for \(t>0\), and has
minimum zero at \(t=1\). Extend to zero by continuity.
All entropy costs use natural logarithms.

## Conditioning and total deficit

Condition on \(Y,S,I\). Each nonempty class is a rectangle.
For fixed \(Y\), \(S\) selects a set of \(L\), and once
it is fixed, \(I\) selects a set of \(H'\). Thus the two
inputs remain independent, also after separately revealing
their residues at all earlier prime squares. Let \(d_{L,j}\)
and \(d_{H,j}\) be the relative entropies of their current
conditional residue laws against uniform modulo \(p_j^2\).
Define
\[
  \delta_j=\min(1,d_{L,j}+d_{H,j}+[p_j\mid y]),\qquad
  a_j=\mathbb E\delta_j,\qquad w_j=\frac2{p_j+2}.
\]
For each graph the probability of a hit is \(1/p_j^2\)
times the density product average in (1). Adding the
disjoint graphs gives conditional failure probability at
least \(w_j(1-\delta_j)\), since
\(2(p_j-1)/p_j^2\ge w_j\).

Let \(P_j\) be the probability of avoiding every forbidden
graph through step \(j\), with \(P_0=1\). Earlier survival
is determined by the exposed information. Multiply the
conditional bound by its indicator and use
\(\mathbb E[1_{\rm earlier}\delta_j]\le a_j\) to get
\[
                P_j\le(1-w_j)P_{j-1}+w_j a_j.             \tag{2}
\]
This step allows selection to correlate the sieve events.

Put \(Q=\prod p_j^2\). By the chain rule and the Chinese
remainder theorem, the sum of the averaged low deficits
is the conditional relative entropy of \(L\bmod Q\)
against uniform, averaged over \(Y,S,I\). The index adds
no information about \(L\) once \(Y,S\) are fixed.
Conditioning on the state and carry adds at most
\(b\log2+\log45\) nats. The high input starts independent
of \(Y,S\), and \(I\) costs at most \(\log n\) nats there.
Before conditioning, an interval of length \(A\) projects
to density at most \(1+Q/A\) relative to uniform, and
similarly for \(D\). The computed bound
\(\log_2 Q<24671064<\ell-256\) absorbs these two initial
deficits and \(X2^{-U}\) within \(2^{-128}\). Hence
\[
 0\le a_j\le1,\qquad
 \sum_j a_j\le {\cal D}_b =
 b\log2+\log(45n)+
 \sum_{\substack{B<p_j\le X}}\frac1{p_j}+2^{-128}.       \tag{3}
\]
For a single prescribed center one must replace the
average bad-center charge by its actual count, and the
large-square charge also needs a fixed-center bound.

## Solving the bound

In (2) the coefficient of \(a_j\) at the end is
\(w_j\prod_{k>j}(1-w_k)\). These coefficients are
nonincreasing since consecutive primes \(p<q\) satisfy
\(1/w_q-1/w_p=(q-p)/2\ge1\). Thus spending a unit of
deficit on an earlier available prime always does at least
as well as spending it later. Write
\[
 T_m=\prod_{j>m}\frac{p_j}{p_j+2},\qquad
 m=\lfloor{\cal D}_b\rfloor,\qquad f={\cal D}_b-m.
\]
Filling the first \(m\) slots and a fraction \(f\) of the
next gives a credited success upper of
\[
                 (1-f)T_m+f T_{m+1}+2^{-35}.             \tag{4}
\]
As a control, discard all \(k\) primes through 768 and
charge every deficit at the largest remaining coefficient.
The resulting upper is \(T_k(1+2{\cal D}_b/768)+2^{-35}\).

| State bits | Fixed cutoff upper | Allocated upper |
|---:|---:|---:|
| 70 | .477242019 | .410513585 |
| 280 | .629893593 | .485528920 |
| 355 | | .499983177 |
| 392 | | .506104496 |

At 356 bits the expression (4) exceeds .500156282, and at
393 it exceeds .506262247. Thus 355 and 392 are the largest
integer exclusions by (4) at .50 and .50617259, respectively.
The next values bound the formula from below, without
implying attainability. In particular a binary linear state
of width \(r\) communicates at most \(r\) bits. The result
at half requires at least 356 bits for that model, or more
than \(2^{355}\) possible messages for a general state before
the free carry. It gives no exponential lower bound on binary
matrix rank or on work. A procedure that rereads the low
part during high-side evaluation is outside this model.

## Replay and costs

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisentropy.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisentropy.py)
counted 538,765 split primes and summed twice their bit
lengths for the CRT bound. It rounded every product and
reciprocal upward on a \(2^{-54}\) grid. Subtracting the
number of primes in grid units bounds each accumulated
rounding error since product factors are at most one.
The center sum is below .091076952. Logarithms use 18
rational terms of the atanh expansion with argument at
most \(1/3\), bounding the tail by a geometric series.

All 4,356 pairs of three-point laws with denominator ten
passed (1). For a separate toy test use
\((L+2H'+I)^2-1\) and \(p=3,5\), with state
\(\lfloor L/3\rfloor\bmod2\) and
\(I=(\lfloor H'/4\rfloor+S)\bmod3\).
Direct pair enumeration gave 24,868 then 16,864 survivors
out of 44,807, and 39,191 then 26,655 out of 70,597 on
the second box. Both passed (2) and the budget check
using marginal CRT prefix counts computed separately.
These checks share one implementation. Independent
production validation remains open.

One run used **.17 M4 CPU seconds** (.16 user, .01 system),
.18 wall and 35,373,056 bytes peak RSS. No accelerator,
training, target powers or new candidate ranking. Even
free evaluation in the excluded class misses the stated
floor. A larger or interactive evaluator still has to fit
the [whole-answer budget](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
of 180.70372–203.84772 T4-days, including its construction
and retries. The separate 86.06894–109.21294 days for proof
and independent replay, two setup and screening hours and
75 reserve days are projections. A next test is to charge
the entire transcript when information can flow both ways.
