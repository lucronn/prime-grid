# A 100,032,611-digit composite that can pass every separate periodic check

The [17,110-bit criterion](grid_inspector_cube_precision.md) takes
the actual count modulo 1,440 small primes. Replacing equality by a
separate congruence in each calculation can give a false prime.
I constructed all 1,440 periods at one actual composite. The
[two-period calculation](grid_inspector_cube_joint.md) avoids this
error by enforcing the congruences on the same point.

[Replay](grid_inspector_cube_periods.py) ·
[Previous check](grid_inspector_cube_directions.md) ·
[Signed and nonnegative filters](grid_inspector_cube_trace.md)

## Two more trial primes

The two eligible primes immediately after 2,279,113 rule out
132 more addresses. As before, joining fourth powers and joining
the four eighth roots produced identical lists, with 233 hits at
2,279,153 and 254 hits at 2,279,161 before previous exclusions.
The remaining hits were disjoint and each has exact valuation one.

| Prime p | New hits | Prime test moduli demonstrating a nonsquare cofactor, with counts |
|---:|---:|---|
| 2,279,153 | 60 | 7 (44), 11 (6), 13 (8), 23 (1), 31 (1) |
| 2,279,161 | 72 | 3 (72) |

For each witness modulus the quadratic character of \(pN\) is
negative. Thus \(N/p\) has another prime to an odd power and
\(C=\tau(N)/2\) is even at every hit. Through **2,279,161** the
cumulative exclusions total **98,365,626**, leaving **35,852,102**.
The packed mask reconstructed by `current_mask()` has SHA-256

~~~text
d09a6ae0e9561f4a81fd46c490cfb476cb1d0473a51a4d93ab4da147fcfb1a97
~~~

The [rough-number model](grid_inspector_prune.md#time-at-the-new-cutoff)
crosses 50% at 6,125,346.42788 independent tests. Thus **6,125,347**
whole tests are required, 341 fewer than at 2,277,377. The allowance
is 5.14844 seconds per test for a 365-day year. The separate-test
extrapolation from the Mersenne benchmark is **431,654 T4-years**.

## A short calculation that gives a wrong answer

Use \(n=16B^2V_A^2,\ N=1+16n^2\). On the box
\(-n/2\le u<n/2,\ 1\le v\le n\), write
\[
              D_n(u,v)=g(u)+v^2-n^2,\qquad g(u)=u+4u^2.
\]
The normalized count C is the number with \(D_n=0\).
Let \(H_n(q)\) be the entire histogram of \(D_n\bmod q\).
If \(n=r+2\ell q\) for even positive r, then
\[
                    H_n(q)=H_r(q)\pmod\ell.
\]
Each interval length increases by \(2\ell\) whole periods, the
start of the u interval moves by \(\ell\) periods, and the target
square is unchanged modulo q. This proves equality entry by entry.
If \(q>r^2\), the smaller histogram at zero equals the genuine
count for r. Thus the periodic answer can describe a different
number precisely.

At address **1,489,713**, take the bits \(0,4,5,8,9,11,12,13,15,17,18,20\).
This number passed every trial through 2,279,113. At \(p=2279161\),
\[
 N\bmod p^2=980201p,\qquad N/p=2\bmod3 .
\]
In particular its true count is even. For each small prime
\(\ell\le12011\) I took the first positive \(r=n\bmod 2\ell\)
in that progression for which \(1+16r^2\) is prime. All 1,440
searches succeeded with \(r\le1234860\). FLINT certified the
small primes and GMP checked them separately. There were 1,305
distinct radii. The largest progression index was 58 from the
least nonnegative residue. The two computations of n modulo each
\(2\ell\) agreed.

Put \(q_\ell=(n-r)/(2\ell)\). Every \(q_\ell>r^2\) by the lower
bound \(n>2^{166096407}\). The separate periodic answers are
therefore **all one**, including modulo two, contradicting the
actual parity. These periods were chosen to produce that failure.
The construction disproves automatic correctness of the replacement
and gives no frequency estimate for accidental false positives.

## Fixed common periods have a different limitation

On periods dividing \(16B^2\), any fixed linear filter on the box
has result \(s V_A^4\) for a constant s by
[complete periods](grid_inspector_cube_trace.md#complete-periods).
This identity holds in the remainder ring modulo M as well.
At most one of the 134,217,728 addresses can then give one.
Indeed a pass makes s a unit. Equality of two fourth powers
modulo M implies equality of the quadratic characters of both
products at every prime \(p\mid M,\ p=1\bmod8\), since
\(4\mid(p-1)/2\). The replay obtains rank 27 over the binary
field from the nonsquare bits of the \(r_i\) at 27 such primes
through 769. Their product has just 222 bits. Thus even the
reduced set distinguishes the two addresses. This argument
concerns common fixed weights. A different filter per address
can behave as in the counterexample above.

## Combining the near periods

For a single even \(n\ge4\) take \(m=n-1,\ h=n+1\).
The entire histogram modulo h vanishes in characteristic two,
by pairing v with \(h-v\). Modulo m the v residues give just
zero and one with odd multiplicity after squaring. On the u side
the complete period pairs under \(u\mapsto-1/4-u\), leaving the
fixed value \(-1/16\) of g and the extra value \(g(-1/2)=1/2\).
Thus at most four histogram entries survive after taking sums
and subtracting one.

Since m and h are coprime and
\(1-n^2\le D_n\le n^2-n/2\), testing zero modulo **both**
on a single point counts C plus just \((u,v)=(0,1)\).
Removing that one yields the exact integer. Direct enumeration
validated 180 complete folds and 64 pairs of histograms. A further
1,024 paired calculations agreed with separate square counts,
including all 181 primes found by FLINT. In one CPU run the joint
lookups took 304.5 ms, the individual square counts 98.5 ms and
the primality checks 0.673 ms. The [shared version](grid_inspector_cube_joint.md)
uses a parity bit to remove the extra contribution on every label.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_cube_periods.py
~~~
