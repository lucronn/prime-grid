# Can one Gaussian ordinate identify a unique label in all 26 bins?

## Protocol · December 20, 2026

The [within-height sieve](prime_norm_window_wheel_quarticfoldpairs.md)
excludes every shared positive second coordinate on the
633-row panel separately at each exponent. Test the stronger
claim for the entire set of \(633\cdot106496\) integers
before TF17. If two heights \(a,b=a+g\) share \(y\),
put \(X=2^a,R=X^2,T=2^g\). The common dyadic norm
forces one of \(x_b\pm x_a\) to be \(kR/2\). Try to
prove \(k=2T^2+r,\ |r|\le2\) and exclude every such
integer at every gap. The prime-researcher agents
propose reducing modulo \(T^2\pm1\) or \(2T^2\pm1\).
Check all sign and orientation cases analytically from
gap ten onward. Independently test the reduction and
the numerical constants, including the boundary gaps.

* At \(1\le g\le9\) the agent's V8 sieve reports
  498,048 initial cells, then 906,737 physical checks
  and zero surviving collisions. Reproduce the
  initial per-gap counts from a different parametrization.
  Use the complete period of the odd part of \(k\)
  and both parities. Lift cells by an independent
  ladder of small-square conditions and require
  every physical lift excluded. Charge discarded
  cells as well. Check the modular arithmetic in a
  second representation with integral denominators.
  Compare with the positive example at heights
  13 and 14, both negative cubic signs and multipliers
  −238,202. Test all short gaps on heights 12 through
  21 for any further positive control. No physical
  target expansion or inference on unresolved labels.
* Test a constructive inverse on a **supplied**
  \(4\mid y,\ y>0\). Use one root at the upper
  exponent. The distance \(d_a\) from that root to
  the nearest multiple of \(R/2\) is nondecreasing.
  For \(y\le R/2\) expect it to equal \(|x_a-R|\)
  at every hit. Try to retain at most seven heights
  by bit lengths and monotonicity over a short strip,
  and to reduce all 633 labels at each height to one
  square and at most five simple comparisons. Test
  all small ordinates on complete short strips,
  including a real collision, both orientations and
  clipping near an axis. On longer supplied ordinates
  compare against scanning all heights. Require exact
  recovery and zero false contributions after direct
  comparison. Price the work of obtaining \(y\) before
  assigning discovery credit.

One low-priority M4 thread, integer controls and no
GPU or cloud. The price comparison uses the
[single-comparison calendar](prime_norm_window_wheel_quarticsingle.md)
with full proof and independent replay.

### Tighter decoding experiment after the first comparison

The first cross-height replay excluded all cases and
recovered the shared ordinate at 13 and 14. Tighten
the decoding goal to **two** possible exponents.
Use the agent's necessary interval for the common
distance in the low-ordinate regime and a stricter
leading-bit sandwich in the upper regime. Require
\(L\ge7,\ V<2^L/16,\ 3H+4\le4L\) for a strip
\([L,H]\) with the same gate restricted to \(|v|\le V\).
These include the real 26 bins. Test every possible
positive multiple of four through the upper norm bound
at \((L,H,V)=(7,8,7),(8,9,15)\). Use a separate square
table for the controls. For the full 633-row width
test injected shared and individual solutions, the
two supplied prime pairs at 70 and a longer strip
of over 100 heights against exhaustive height checks
from an independent Newton root. Include coordinates
larger than every possible root, the transitions on
both sides of the regime cutoff and the two endpoints.
Retain any counterexample to checking just one height.
Time the inverse and the enumeration separately on the
long controls. No extrapolation from these small clocks.

### Matched timing control

The first long comparison changed both the root lift and
the height search. Now share the root, upper rejection,
distance, edge shortcut, coefficient check and gate.
Let the scan skip all heights too small to admit this
ordinate. Compare the two searches on the same 228 long
inputs plus the five shared controls and both supplied
prime representations. Check both against the independent
enumeration. Time two batches in each order, reporting
CPU seconds per pass without the independent oracle.
The comparison can measure supplied-coordinate work only.

## Separation on the entire panel

There are **67,411,968 labels**, using all 633 rows at
\(83{,}048{,}202\le a\le83{,}154{,}697\), before the
small-prime sieve. Write \(X=2^a,\ R=X^2\) and
\(N_a=R^2+t_a XR+v_aR+1\). Use the
[signed gate](prime_norm_window_wheel_quarticforced.py),
so \(t_a=\pm1,\ |v_a|\le239\), with \(-3,-2,-1,0,2\)
removed and \(v_a+(-1)^a t_a\ne1\bmod3\).
Consider positive \(x^2+y^2=N_a\) with odd \(x\).
Then \(4\mid y\) and \(x\equiv\pm1\bmod8\).
**Each y occurs at most once**, even across different
heights and without requiring primitivity. The
[within-height proof](prime_norm_window_wheel_quarticfoldpairs.md)
covers equal heights. Here are the other cases.

Let \(b=a+g,\ T=2^g,\ g>0\). At a collision,

\[
 x_b^2-x_a^2=RD,\quad
 D=(T^4-1)X^2+(t_bT^3-t_a)X+T^2v_b-v_a.
\]

One of the two factors \(x_b\pm x_a\) has valuation
one at two. Hence the other is \(kR/2\) and the first
is \(2q\), where \(q=D/k\equiv\pm1\bmod8\) by
\(x_b=kR/4+q\). Also \(x_a=|kR/4-q|\).
In the physical strip \(X\ge4096T^3\). Even
\(X\ge4096,\ T\le X/8\) suffices for
\[
 x_a<R+X,\qquad (T^2-1/4)R<x_b<(T^2+1/4)R.
\]
For the lower bound compare \(x_b^2\ge RD\) with
\((T^2-1/4)^2R^2\). The deficit from \(T^4\) in
\(D/R\) is at most \(1+T^2/8+1/X+239(T^2+1)/X^2\),
less than \(T^2/2-1/16\) for \(T\ge2\). For the upper
bound use \(x_b^2\le N_b\) directly. Thus
\(k=2T^2+r,\ r\in\{-2,-1,0,1,2\}\).

### All gaps at least ten

* For \(r=0\), divisibility by \(T^2\) would require
  \(T^2\mid v_a\), impossible.
* For \(r=2e,\ e=\pm1\), reduce modulo \(K=T^2+e\).
  We need \(-(et_bT+t_a)X-ev_b-v_a=0\bmod K\).
  Reduce the exponent of \(X\) modulo \(2g\) up to sign.
  Either the remainder is below \(g\), or the extra
  factor \(T\) converts \(T^2\) to \(-e\). In both
  cases the nonconstant part has a representative
  \((\pm T\pm1)z,\ 1\le z\le T/2\), of absolute value
  strictly between 478 and \(K-478\).
* For \(r=\pm1\), put \(K=2T^2+r,\ z=2^{a\bmod(2g+1)}\)
  and \(s=(-r)^{\lfloor a/(2g+1)\rfloor}\). Then
  \(X\equiv sz\bmod K\). The residue of \(-4D\) is
  \[
   F=3z^2+2rst_bTz+4st_a z+C,\quad
   C=2rv_b+4v_a,\quad |C|\le1434 .
  \]
  If \(z\le T/2\), concavity gives
  \((2T-4-3z)z\ge\min(2T-7,T^2/4-2T)>1434\).
  Thus \(0<|F|\le7T^2/4+2T+1434<K\).
  At \(z=T\), reduce \(2F\) to the odd integer
  \(-r(3+2rst_b)+8st_aT+2C\) of magnitude below \(K\).
  For \(z=TU,\ 2\le U\le T\), reduce \(2F\) to
  \[
   J=-3rU^2-2st_bU+8st_aTU+2C.
  \]
  If \(U\le T/8\), the \(8TU\) term dominates and
  \(|J|\le67T^2/64+2T+2868<K\). Otherwise \(U=T/d\)
  with \(d=1,2,4\). Reduce \(2d^2J\) to
  \(3-8rst_a d-4st_b dT+4d^2C\), odd and of
  magnitude at most \(35+16T+91776<K\).

All inequalities hold from \(T=1024\) onward. The two
prime-researcher agents independently obtained large-gap
exclusions. The replay checked 13,648 modular reductions
on selected gaps from 10 to 1,024 including boundary cases.

### Finite short-gap proof

For each k take the least even period h of two modulo
its odd part. At each residue a use \(a+16h\) for
powers modulo \(8k\). This also kills the two-part
since \(v_2(8k)\le22\). Enumerate
\(\delta=T^2v_b-v_a\) satisfying \(D\equiv\pm k\bmod8k\),
then intersect both multiplier bounds and gates.
Lift the surviving cells by successive least common
multiples with 6, 12, 60, 180, 360 and 2,520. At each
stage use every fresh odd prime through 1,600 coprime
to k whose order divides the period. Require
\[
 W/R=R+t_aX+v_a+(1-(kR/4-D/k)^2)/R
\]
to be a square, allowing zero. Here \(W=y^2\), and
\(R\) is a square unit. Lift the remaining cells into
the actual height range through \(H-g\). Use fresh
primes on the individual lifts. The table gives counts
before the ladder and just before the final prime checks.

| gap | initial cells | physical lifts | largest cleanup prime |
| ---: | ---: | ---: | ---: |
| 1 | 301375 | 195248 | 191 |
| 2 | 126701 | 47589 | 149 |
| 3 | 44604 | 14996 | 157 |
| 4 | 14240 | 3045 | 167 |
| 5 | 5278 | 192 | 101 |
| 6 | 3516 | 0 | |
| 7 | 1774 | 0 | |
| 8 | 560 | 0 | |
| 9 | 0 | 0 | |

All 261,070 physical lifts failed. An independent V8
calculation by the agent used the reverse multiplier
lookup, the ladder 4, 12, 24, 120, 360, 720 and the
integer residual \(16k^2N_a-(k^2R-4D)^2\). It obtained
the same 498,048 starting cells and excluded all 906,737
of its physical lifts with 7,566,965 modular queries.

Directly joining the actual small residues, including
before periodicity, gave 1,031,259 lifts at \(12\le a\le21\)
and \(1\le g\le9\). Exactly one collision survived, also
recovered by the periodic check through gap four and
by the agent. At heights 13 and 14, signs both negative,
multipliers −238 and 202, the odd coordinates 67,099,481
and 268,426,073 share **832,796**.

## Decoding without scanning heights

Given a positive multiple of four y, compute \(y^2\)
and one root \(z=1+8h\) of \(1-y^2\bmod 2^{2H}\)
by Newton doubling on \(h+4h^2=-y^2/16\), updating
the inverse derivative too. The distance \(d_a\) from
z to the closest multiple of \(R/2\) is nondecreasing
by nesting. Odd square roots give \(x\equiv\pm z\bmod R/2\).
Hence \(0<d_a<R/4\). Throughout the stated strip
\(0<x<33R/32\). When \(y\le R/2\) we have
\(x>6R/7\) by the norm equation, so \(x=R\pm d_a\).

**Lower ordinates.** If \(y^2\le4X_H^3\), with
\(X_j=2^j,\ R_j=4^j\), then \(y\le R_L/2\).
Also
\[
 |R-x|\le (4+17/16)X_H^3/((1+6/7)R_L)<R_L/4.
\]
Thus every hit has the same \(d=d_L\). Put
\(Z=d^2+y^2-1\). A necessary interval is
\[
 l(X)=X^2(|X-2d|-V)\le Z\le X^2(X+2d+V)=u(X).
\]
On \(2X\le d\), the gap \(l(2X)-u(X)=X^2(6d-9X-5V)\)
is positive. On \(X\ge2d\) the gap is
\(X^2(7X-10d-5V)>0\). Binary search for the first
\(u(X)\ge Z\) in each outer range. The open middle
\(d<X<2d\) has at most one dyadic point \(2A\).
Three hits would require \(u(A)\ge l(2A),l(4A)\)
by monotonicity on the outer ranges. Consequently
\(d\le3A/2+5V/6\) and \(d\ge63A/34-V/2\), impossible
since \(A\ge2^L>16V\).

**Upper ordinates.** Now \(y^2>4X_H^3\). The edge
\(R/2<y<33R/32\) admits at most one height by size.
Else \(6R/7<x<R\). Using
\(Rd_a=R(y^2-t_aXR-v_aR-1)/(R+x)\) gives
\[
 (47/128)y^2<Rd_a<(11/16)y^2.
\]
The integer \(E=2a+\lfloor\log_2 d_a\rfloor\) rises
by at least two at each step. At a hit
\(47y^2/256<2^E<11y^2/16\), a ratio \(176/47<4\).
One binary search therefore gives at most one further
height. This proves the two-height bound in both regimes.

At a proposed height require \(R\mid Z=d_a^2+y^2-1\)
before reading the quotient. For each \(x=jR/2\pm d_a\)
take \(j=0,1,2\), positive sign only for zero and
only \(j=2\) away from the edge. The coefficient
\(c=Z/R+(j^2/4-1)R\pm jd_a\) must lie in the disjoint
windows \(tX+[-V,V]\) and pass the gate. This uses
one shared y square, one shared root, logarithmically
many height probes and at most two further squares.
Primitivity can be checked on the returned pairs.

## Checks and cost

The first version missed the integral-quotient check.
At \(y=528,L=7,H=8,V=7\), \(d=127\) and
\(Z\bmod65536=32768\), producing the spurious
\((a,v,t,x)=(8,6,-1,65409)\). This is a permanent control.
After correction all 16,448 and 65,664 ordinates on the
two complete strips matched the direct square table.
There were 23 and 83 representations. Fifteen required
the second height. All five planted collisions and both
known prime pairs at height 70 were recovered.

On 228 larger inputs spanning heights 410 through 545,
122 retained no height, 78 retained one and 28 retained
two. The independent signed enumeration agreed. Over
eight matched passes of 235 inputs the shared-root scan
used .541553 CPU seconds and the narrowed search .029756,
**18.20× or 94.51% saved** in this supplied-y subroutine.
The input mix includes synthetic misses. It gives no
measured rate for discovering occupied ordinates.

The [replay](prime_norm_window_wheel_quarticcrossheight.py)
used 7.75 CPU and 8.16 wall seconds across six M4
invocations including failed controls, peak 156,696,576
bytes. Agent work was separate and unmetered. Append
the option `--decoder` for just the long and matched checks.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticcrossheight.py
~~~

No GPU, cloud or physical verdict. The 9,306,635 TF17
survivors and 2,182,725 scheduled slots retain the
259,378.68 projected years at .500099617650, including
screening, proof, fallback and independent replay.
Next test how many high bits a supplied y can omit
and whether whole intervals can be excluded cheaply.
