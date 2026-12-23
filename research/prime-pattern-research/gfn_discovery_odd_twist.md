# Odd transform lengths with a binary negacyclic transform

## Protocol before arithmetic checks · December 21, 2026

For \(N=(2^a d^r)^{2^k}+1\), \(m=r2^s\), test whether a
permutation and signs can replace both odd roots and the fractional
power of two in a weighted square. Compare every lifted coefficient
against direct integer pair products, and every residue against the
ordinary big-integer square. In a splitting field also check a direct
length-m transform with the fractional weights. Require agreement on
the full panel, including fields with no odd-length root and fields
where two has no r-th root. Drop the permutation sign and the
terminal factor of two separately as negative controls.

Freeze \(r=3,5,7,9\), \(s=1,2,3,4\), \(d=257\), with
\((a,k)=(1,s),(r-1,s+2)\). The first case includes odd radices,
the second uses all even radices. Force a largest-bound output
on the even cases. Check both multipliers 1 and 3 and three
simultaneous nearest-integer carry sweeps, followed by reuse of
the resulting digits. Reject the deterministic lift if a coefficient
exceeds its range or the final digits exceed half the local radix
plus one. Use only these reduced arithmetic fixtures, with no
candidate labels or inferred device timings.

## Follow-up before testing two sweeps

Two sweeps left 24 of the first 128 squares outside half plus one.
Increase the redundant digit margin to \(H+2\) with \(H=h(2r-1)\),
where \(h=2^s\). Require that bound after two sweeps whenever
\(\min R_i\ge16(H+2)\). Use the same r and s with \(d=65537\),
so all cases meet the condition. Halve the guaranteed product
threshold using the exact diagonal parity rule below. Require a
correct lift on every step and a detected parity mutation in
each fixture. Check a five-square cubic interpolation against
the direct formula, including a field dividing d.

The two-sweep bound passed on the second panel. Test the same
replay with a single simultaneous predecessor projection rounded
only after combining both terms. Give a separately decoded wrong
parity the same odd-field words and check it against the integer
oracle. Keep the two-sweep output as a control.

## A sign permutation suffices

Take odd \(r>1\), \(1\le s\le k\), \(a>0\),
\(\gcd(a,r)=1\), odd \(d>0\). Define

\[
 h=2^s,\quad m=rh,\quad b=a2^{k-s},\quad D=d^{2^{k-s}},
 \quad v_i=\lceil bi/r\rceil,\quad e_i=rv_i-bi.
\]

Use \(W_i=D^i2^{v_i}\) and local radices \(R_i=W_{i+1}/W_i\).
Then \(e_i\) is the least nonnegative residue of \(-bi\bmod r\),
\(e_{i+r}=e_i\), \(R_{i+r}=R_i\), \(W_m=N-1\), and
\(W_{i+m}=W_i(N-1)\). For \(i+\ell=j+um\), \(0\le j<m\),

\[
 W_i W_\ell \equiv
 (-1)^u 2^{\lfloor(e_i+e_\ell)/r\rfloor} W_j\pmod N.
\]

Thus when a field contains both a primitive \(2m\)-th root and
\(t^r=2\), a conventional negacyclic transform weighted by
\(t^{e_i}\) at input and \(t^{-e_j}\) at output works.
There is also an exact construction using only a primitive
\(2h\)-th root. Map the digit at i to

\[
 y^i z^{e_i}=(-1)^{\lfloor i/h\rfloor}y^{i\bmod h}z^{e_i}
 \quad\text{in}\quad
 \mathbb F_p[y,z]/(y^h+1,z^r-2).
\]

The coordinates \((i\bmod h,e_i)\) are a permutation since b
and h are both units modulo r. In a product, \(y^m=-1\) since
r is odd. Reducing the z exponent supplies exactly the missing
factor of two. Undoing the same signs and the permutation gives
the desired coefficients. This argument holds even when \(p\mid d\).

Perform r length-h negacyclic transforms in each direction per
field. At each of the h frequencies square in \(z^r=2\). For
\(r=3\) the coefficients are \(A^2+4BC,\ 2AB+2C^2,\ B^2+2AC\).
That costs six variable products with small fixed doublings.
Alternatively let \(s_j=(A+jB+j^2C)^2\) for \(j=0,1,-1,2\)
and \(s_\infty=C^2\). Compute

\[
 V=s_1+s_{-1}-2s_0-2s_\infty,\qquad
 U=s_2-s_0-2V-16s_\infty-s_1+s_{-1}=12BC.
\]

The three outputs times six are
\(6s_0+2U,\ 3(s_1-s_{-1})-U+12s_\infty,\ 3V\).
For \(p>3\) the inverse transform can absorb \(1/6\), saving
one of six terminal products at the cost of additional additions,
scaling and range corrections. A radix-two implementation with
all h frequencies exposed costs \(ms\) butterflies round trip,
plus \(5h\) or \(6h\) cubic terminal products per field and the
data movement for the permutation and carry. Stopping the binary
transform early leaves a joint terminal algebra \(y^c=\eta\),
\(z^r=2\), for a length-c unfinished block. Those products need
separate pricing before comparison with a binary octet kernel.

## Exact deterministic lift

Suppose \(|x_i|\le\beta R_i\) for every digit. For the unscaled
square coefficient \(c_j\), indexed cyclically, an exact upper
bound is

\[
 |c_j|\le C_j=\beta^2 h(2r-1-e_{j+2})R_jR_{j+1}.
\]

Indeed, the old pair weight times \(R_iR_\ell\) is exactly
\(R_jR_{j+1}\) times the weight for the pair \(i+1,\ell+1\).
This follows by subtracting the ceiling identities before and
after the shift, extending indices periodically. For fixed j the
shifted pair has weight two precisely when \(e_{i+1}>e_{j+2}\).
Each of the r phases occurs h times. The formula sums those
individual upper bounds. If all radices are even and \(\beta=1/2\),
the uniform maximum is sharp. Every maximizing phase occurs at
some odd j because r is odd and h is even. At odd j there are
no diagonal pairs, so choose each paired sign product to cancel
its wrap sign and set all magnitudes to half their radix.

Use distinct odd fields of product \(Q>2\max_j C_j\) for an
ordinary centered lift, then apply the multiplier \(\lambda=1,3\).
With exact input parity, \(Q>\max_j C_j\) suffices by lifting
modulo \(2Q\). Cross terms in the square vanish modulo two.
Odd j therefore has parity zero. At \(j=2i\), \(0\le i<m/2\),
the two diagonal indices i and \(i+m/2\) have the same phase.
If \(2e_i\ge r\) both terms vanish modulo two. Otherwise use
\((x_i+x_{i+m/2})\bmod2\). Only \(m(r+1)/(4r)\) outputs need
any parity lookup. This bound assumes correct input parities
and charges the unscaled square range before multiplication.

## Simultaneous carries

Write J for the signed forward shift, R for the diagonal matrix of
local radices, and \(L=\min_i R_i\). For \(X=\lambda c\) the
update \(X-Rq+Jq\) preserves the value modulo N for every integer
vector q. Put \(H=h(2r-1)\). Taking \(q=\operatorname{round}(R^{-1}X)\)
simultaneously leaves each coordinate bounded by
\(R_i/2+1/2+3\beta^2 H R_i\). Repeating the sweep gives
\(R_i/2+1+1/(2L)+3\beta^2 H\). With
\(\beta=1/2+1/L\) and \(1+1/(2L)+3\beta^2H<L\), the third set of
quotients has magnitude at most one. The half-plus-one invariant
then holds again.

An initial balanced encoding exists for every residue. The
intervals \([-\lfloor R_i/2\rfloor,\lfloor R_i/2\rfloor]\)
give consecutive sums because each new radix contributes at
least \(R_i\) digit choices. Their total span in integer values
is \(1+\sum_i 2\lfloor R_i/2\rfloor W_i=W_m+\sum_{R_i\ {\rm even}}W_i\).
At least one radix is even, so this covers at least N values.

For \(L\ge16(H+2)\), instead take
\(\beta=1/2+(H+2)/L\le9/16\). Two sweeps restore the looser
invariant \(|x_i|\le R_i/2+H+2\), since \(3\beta^2\le243/256\).
The same bound holds with one simultaneous projection

\[
 q=\operatorname{round}\big(R^{-1}X+R^{-1}J R^{-1}X\big).
\]

Expanding \(X-Rq+Jq\) cancels the immediate predecessor. The
second predecessor contributes at most \(3\beta^2H\), and the
two rounding errors contribute at most \(R_i/2+1/2\). This
requires exact projection or a separately bounded implementation.
The deterministic lift uses a guard of order m in squared-radix
units. A probabilistic midpoint guard would need a new proof
for the weighted coefficients.

## Replay and scope

Run the [integer and transform oracle](gfn_discovery_odd_twist.py)
with `rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_odd_twist.py`.
The two choices of d give 64 distinct fixtures. The second set
also ran with the fused carry, totaling 384 square updates and
17,280 lifted words. Every fixture detected both dropping the
permutation signs and omitting the terminal factor of two in
separate controls. All even-radix cases hit the stated
half-radix bound. Every wrong parity in the second panel changed
the lift while matching the odd fields. The three-sweep, relaxed
two-sweep and fused updates all passed, including reuse of each
output on the next step. The original stricter two-sweep rule
failed on 24 of 128 updates.

Each fixture compared to the weighted transform in a splitting
field and to an incomplete transform in a field with \(2m\mid p-1\)
but no r-th root of two. The CRT replay used \(p=d\) as one field,
where \(r\nmid p-1\). The final run took 0.67 CPU / 0.69 elapsed
seconds on one low-priority M4 thread, peak RSS 18,677,760 bytes.
All three timed runs totaled 1.33 CPU / 1.38 elapsed seconds.
No GPU or cloud use. These arithmetic checks give 0% credited
campaign savings, 1×, against the [funded baseline](gfn_discovery_survival.md#joint-support-and-revised-50-price).
The new family needs independent candidate supply, screening,
proof, replay, device and retry costs before any equal-odds price.
