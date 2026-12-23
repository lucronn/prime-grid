# Fixed rational indices for the two block coefficients

## Protocol · 2026-12-19

For \(n\) odd and at least three, reindex each absolute
block by the overshoot \(x=na-tM\), writing
\(M=2^m,\ a=\lceil tM/n\rceil,\ 0\le t<n\). Predict
that the two bits in (6) of the
[Artin–Schreier calculation](quadratic_line_radius_strip_singular_grid_cmartin.md)
are successive binary sections of a single series at
the rational index \(x/n\). Use the actual address
factor \(Y^{-1-r}\), including \(r/M\) odd. Test whether
the [four-block theorem](quadratic_line_radius_strip_singular_grid_cmjetfour.md)
gives another section from the same cut with a single
correction. Try to remove that correction or replace it
by a dependence on the parity of \(x\).

Compare with a direct finite block of spectral pairs
at \(M=4,8\), then \(16\) where feasible. Use lengths
3, 5, 7 first, then 9, 11 and 13. Include every
address modulo \(4M\), actual low-zero addresses,
empty blocks and both next digits. Check \(x=0\)
independently against direct walks. For a different
check recompute the cut for \(M=4\) from the actual
determinant, including its negative Laurent positions.
Reject on a single identity failure. Price any gain
including the required determinant precision. Check
whether the short period of the rational input digits
also holds for the selected output bits on small data.
No fitted model, large powers, GPU or cloud.

## Follow the overshoot through every scale

For \(x=0,\ldots,n-1\) and \(M=2^m,\ m\ge1\) set
\[
 t_m=(-x/M)\bmod n,\qquad
 a_m=(t_m M+x)/n=\lceil t_m M/n\rceil .
\]
The residues \(t_m\) permute \(0,\ldots,n-1\).
One has \(0\le a_m\le M\); the endpoint \(M\)
occurs when \(x>0\) is divisible by \(M\). This is
an empty block at this scale. For \(x=0\) take
\(a_m=t_m=0\). The updates are
\[
 t_{m+1}=(t_m+n(t_m\bmod2))/2,\qquad
 a_{m+1}=a_m+M(t_m\bmod2).                                    \tag{1}
\]
Thus \(a_m\) tends two-adically to \(\xi=x/n\).
The input \(t_m\) repeats with period dividing
\(\operatorname{ord}_n(2)\), exactly that order for
a unit \(x\bmod n\). This is a statement about the
indices of the cuts.

Write \(Y=1+z,\ X=z^2Y\) and
\(V_i=\operatorname{Tr}_{4/2}((\gamma_i/Y^i)^n)\).
The [translated congruence](quadratic_line_radius_strip_singular_grid_cmrootcut.md)
extends \(V_i\) uniquely to all two-adic integer
indices. Indeed the first \(2M\) digits depend only
on \(i\bmod M\) for every dyadic \(M\ge2\).
Define **one series per overshoot**, with no scale
or requested slot in its definition,
\[
 F_x=z^n X^x \sum_{j\ge0}X^{nj}V_{\xi+j},\qquad
 R_{x,m}(r)=[z^{2M-1}]\,Y^{-1-r} F_x .                       \tag{2}
\]
Use the same definition at \(m=0\). In particular
\(F_0\) is exactly the original cone trace. By the
[top coefficient identity](quadratic_line_radius_strip_singular_grid_cmcontract.md),
\(R_{0,m}(r)\) is the true walk bit at width \(2M\)
and group slot \(r\bmod 2M\).

Write \(a=a_m,\ t=t_m\) and let \(L_a\) be the
[normalized determinant cut](quadratic_line_radius_strip_singular_grid_cmcutpair.md).
Then
\[
 \begin{aligned}
 F_x&=Y^{-tM} z^{2x}L_a\bmod z^{2M}\\
    &=z^n\sum_{tM\le ni<(t+1)M}X^{ni-tM}V_i
                                                     \bmod z^{2M}.     \tag{3}
 \end{aligned}
\]
Indeed replacing \(\xi\) by \(a\) in (2) is valid at
this precision. Expanding \(X\) cancels \(Y^{ni}\)
against the translation in \(V_i\), leaving the
common exponent \(-tM\). The omitted upper terms
have order at least \(2M+n\).

Consequently both requested coefficients of the
shifted absolute block are consecutive values
\(R_{x,m-1}(r), R_{x,m}(r)\). To see the dependence
on the original shift, put
\[
 B_h(r)=[z^{h-1-2x}]\,Y^{-1-r}L_a ,
\]
taking a negative index to give zero. Then
\[
 R_{x,m-1}(r)=B_M(r),\qquad
 R_{x,m}(r)=B_{2M}(r)+(t\bmod2)B_M(r).                       \tag{4}
\]
When \(r/M\) is an odd integer this pair is precisely
\[
 \left(B_M(0),\ B_{2M}(0)+(1+(t\bmod2))B_M(0)\right),
\]
the two bits of the absolute Artin–Schreier arrays.
The extra one is required because
\(Y^{-r}=1+z^M\bmod z^{2M}\). This is the case at
the actual low cutoff. In the cubic algebra after
raising by \(M\), the array index becomes
\(U^{Mt}=U^{-x}\) since \(U^n=1\). Thus both the
series and the final row index are fixed across scales.

## One more section at the same boundary

For every \(M\ge4\) and odd \(n\ge3\),
\[
 \boxed{\displaystyle F_x=(1+(t\bmod2)z^{3M})\,
                  Y^{-tM} z^{2x} L_a\bmod z^{4M}.}            \tag{5}
\]
The common quotient in the four-block theorem, divided
by \(Y^M\), is \(1+z^{3M}\bmod z^{4M-2}\).
The index-dependent discrepancy at \(4M-2\) is beyond
the required precision after multiplying by \(z^n X^x\).
Odd powering retains the same binary multiplier at this
precision, and the coefficient trace commutes with it.
Now use (1) to replace \(a_{m+1}\) by \(a_m\) in the
first line of (3) at the doubled scale, or equivalently
apply the quotient directly inside the sum (2).
This proves (5). In particular
\[
 R_{x,m+1}(r)=[z^{4M-1-2x}]Y^{-1-r-tM}L_a
                      +(t\bmod2)R_{x,m-1}(r).                 \tag{6}
\]
In the first term the exponent of \(Y\) retains
\(t\bmod4\), even though the extra term needs only
\(t\bmod2\). This is a lookahead from the same
**index**, with increased required precision. It
does not reconstruct an unknown section from two
known bits.

## Evidence and cost

At \(n=332981293,\ k=165309972\) the phase is
\(k=72\bmod84\), with \(2^k=90643101\bmod n\).
The inverse is \(4096\bmod n\). At \(x=1\) the
block index is \(332977197\); the block \(t=1\)
corresponds to \(x=242338192\). Equations (2) and (4)
organize all 332,981,293 boundaries of the low
calculation in one common order. Coefficients through
\(2M-1-2x\), or \(4M-1-2x\) for (6), are still
needed at each cut. The individual-column sensitivity
bound of the Artin–Schreier calculation still applies
to forming its arrays. That bound depends on independent
column access. A recurrence exploiting the true
transfer jointly could avoid that representation.

The [replay](quadratic_line_radius_strip_singular_grid_cmrays.py)
matched 144 finite blocks including 34 empty intervals
and 63 changes of cut index. It checked 5,376 addresses
through (6), including 3,696 at the fresh lengths
and 2,392 ones. Omitting the extra term failed 344
times. Using the parity of \(x\) failed 432 times.
The absolute basis matched 288 pairs and direct cone
walks matched 672 slots at \(x=0\). A separate depth-five
determinant gave 48 checks at \(M=4\), with full
relative precision 16 except at \(a=4\), where eight
digits suffice since \(x\ge4\). Independent paper
review checked the rational limit, the lost orders
in (5) and the address adjustment in (4).

On comparing the sections at \(r=0\) one input
period apart, 12 of 28 returns of \(t_m\) changed
the output. For \(n=3,\ x=1\), at \(M=2\) and 8
the same \(t=1\) gives respectively zero and one.
This rejects universal repetition from the first
scale. Eventual repetition or a larger finite state
description at a particular length remains open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmrays.py
~~~

The initial run exposed the empty-block endpoint
\(a_m=M\) when a zero residue represented a positive
multiple of \(M\). The corrected calculation uses
\(t_m\) first, retaining that endpoint. The runs
used 1.53 and 1.57 M4 CPU seconds, **3.10 CPU seconds**
total, 3.17 summed wall, peak RSS 22,773,760 bytes.
No production powers, training, GPU or cloud.
