# A root-free orbit for all seven detection rows

## Protocol · 2026-12-18

Use the [23-reply masks](quadratic_line_radius_strip_blocks.md),
the [Gaussian source](quadratic_line_radius_euler_sources.md) and the
[two-lift sweep](quadratic_line_radius_rotation.md). Test whether
multiplication by \((-63+16i)/65\) generates all oriented norm pairs
at the common binary precision in \(X/32\) steps. Predict that tracking
the address as well as the coordinates removes all large squares and
root extractions from the inner loop. Count all steps after combining
the real requests. Require a smaller visit count for any claimed
reduction in the exponent of work.

* At \(X=2^a\), odd \(a=7,\ldots,19\), check the exact period, all
  coordinates, both addresses, norm and boundary. Compare every address
  to a separate positive square-residue enumeration. Compare paired
  root lifting and recurrence on identical requests, including the
  complete seven-row output. Require failures on dropping one lift or
  the parity condition on the carries.
* At \(a=11,13,15,17\), take \(L=1\), six signed arrays of four low
  vertices, all 453 blocks, primes 7 and 17, cofactor 11 and seed 65641.
  Check the Gaussian replacement against independent positive odd
  counts for \(x^2+8y^2\), including extraction by parity after an odd row.
  Charge setup, discarded terms, collisions and lookups. The short cofactor
  is an arithmetic control only. One low-priority thread, no target powers,
  training or accelerator.

## Combining the terms first

Write \(X=2^a,\ A=X-1\). For each signed odd argument \(t\) of a
retained block use \(N_t=A^2-X(Lt)^2\). Discard nonpositive labels.
The [source identity](quadratic_line_radius_euler_sources.md) replaces
the positive odd count for \(x^2+8y^2=N_t\) by that for
\(x^2+16y^2=N_t\), including imprimitive inputs. Since \(Lt\) is odd,
\[
 N_t=1+X(5+8D_t),\qquad D_t=(X-7-(Lt)^2)/8.
\]
XOR the seven-bit block tags from **all six arrays** at each \(D_t\)
to obtain \(W(D)\), zero outside \([0,X/8)\). This incorporates duplicate
slots, opposite signs and every cross-array cancellation. The requested
vector is the XOR of \(W(D)\) over Gaussian points with address \(D\).
Recovery can keep one parity bit per distinct input address during the
same scan, including those whose total tag has canceled. The original
slot order is needed during descent.

## One orbit with a running norm

Choose the signs so \(x=1\bmod4\), \(v=4y=4\bmod16\). Work on
\[
 x^2+v^2=1+5X\bmod8X,\qquad -X<x<X,\quad 0<v<X .
\]
For \(a\ge7\), reduction modulo 128 gives \(x=25\bmod64\).
At fixed \(x\) there is at most one such \(v\), since
\(v+v'=8\bmod16\) and \(8X\mid(v-v')(v+v')\) would force
\(X\mid v-v'\). The other possible signed lift is \(v-X\).
Thus one row contributes exactly
\[
 W(D)\oplus W(D+X/8-v/4),\qquad D=(x^2+v^2-1-5X)/(8X).
\]
This covers the full positive window because both coordinates of every
desired point have absolute value below \(X\). Each has exactly one
orientation with the required residues.

Start with \((-3+4i)R/5,\ R=1+5X/2\), of norm \(R^2=1+5X+8X(25X/32)\).
Normalize this start, then repeatedly multiply the current point by
\(G=(-63+16i)/65\) and normalize. Since \(63^2+16^2=65^2\), the
unadjusted rotation preserves the previous address exactly.

For raw numerator \((u,w)\), denominator \(d=5\) or \(65\), and raw
address \(D_0\), normalize by
\[
 x=(u+2Xk)/d,\qquad v=(w+X\ell/2)/d,\qquad k=\ell\bmod2 .
\]
Choose \(k\) modulo \(d\) for integrality and center \(x\).
Choose \(\ell\) modulo \(d\) for integrality, match the parity of \(k\)
and reduce \(v\) to \([0,X)\) by shifting \(\ell\) by multiples of \(2d\).
Odd \(d\) makes both modular choices possible. These shifts retain the oriented residues.
The change in the numerator norm is \(4X(k+\ell)\bmod8X\),
as \(u\) is odd and \(w=4\bmod8\). Consequently
\[
 D=D_0+
 \frac{4ku+\ell w+4Xk^2+(X/4)\ell^2}{8d^2}
\]
is integral. In a rotation \(u=-63x-16v,\ w=16x-63v\);
both have magnitude below \(79X\), so \(|k|<72,\ |\ell|<288\).
All updates use addition, shifts, small multipliers and division by
small constants. The divisions by \(X\) for centering are shifts.
Large squares still enter construction of the requested addresses.

### Exact period

The reduction modulo \((2X,X/2)\) on real and imaginary coordinates
commutes with multiplication by \(G\) because its imaginary numerator
is a multiple of four. In the rationals with odd denominators,
write \(G^h=r+is\) for \(h>0\). Then
\[
 v_2(s)=4+v_2(h),\qquad v_2(r-1)=7+2v_2(h).
\]
Squaring replaces \(s\) by \(2rs\) with \(r=1\bmod4\).
Taking an odd power preserves the imaginary valuation by binomial
expansion. Finally \((1-r)(1+r)=s^2\).
For an oriented point the real displacement \(x(r-1)-vs\) has
valuation exactly \(6+v_2(h)\), as its second term has the smaller
valuation. Thus there are \(X/32\) different real residues modulo
\(2X\) before the first return. These exhaust the \(X/32\) possible
abscissas. Uniqueness of \(v\) proves return of the entire state.

## Replay and price

The [replay](quadratic_line_radius_strip_norms.py) covered 21,844
rows and 87,376 addresses over the seven heights. There were 34,352
in-window lifts. A separate positive square table matched every bit.
Ignoring carry parity produced 10,993 invalid congruences. Retaining
only \(v>0\) changed 9,878 address bits.

At the four signed heights, three searches per height gave 130,464
slots, 16,712 positive visits, 179 distinct addresses summed over heights
and 177 nonzero combined weights. The short cofactor causes heavy reuse.
At \(a=15\) the prime seven divides \(A\), and the sampler excludes its
single merged root. All 84 row bits agreed with direct positive counts,
and the twelve descents each found a mark on a multiple-mark support.
These are arithmetic checks with no estimate of prime density.

| Height | Rows | Binary root sweep, CPU ms | Orbit, CPU ms |
| ---: | ---: | ---: | ---: |
| 11 | 64 | .096 | .083 |
| 13 | 256 | .286 | .206 |
| 15 | 1,024 | 1.225 | .881 |
| 17 | 4,096 | 5.304 | 4.205 |
| 19 | 16,384 | 28.138 | 14.751 |

The paired timers cover the two scalar contractions on prepared weights,
including clipping and dictionary lookups. At 19 the control is parity
of the entire window. Each timing is one short run. The full replay with
setup, controls and extraction used .93 user and .10 system CPU seconds,
1.22 wall seconds and 98,566,144 bytes peak RSS on the M4.

At \(a=166096417\) both methods still visit \(2^{166096412}\) rows.
Even one bit of traffic per row at 320 decimal GB/s takes over
\(2^{166096345}\) years. Packing all 5,566,464 requested addresses at
20,762,052 bytes apiece would take 115,571,215,024,128 bytes before
indexing. Regeneration can trade storage for work. The [23-reply
price](quadratic_line_radius_strip_blocks.md) leaves 799,246–895,870
seconds per answer after padded slots, reserve, proof and independent
replay. The orbit misses that allowance even if shared across the
entire search. A faster scalar method would need to skip runs of the
orbit while summing their address weights and both signed lifts.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_norms.py
~~~
