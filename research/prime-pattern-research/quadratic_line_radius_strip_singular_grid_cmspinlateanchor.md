# Recovering a signed parent from a different branch

## Protocol · 2026-12-19

In the [rounded child sum](quadratic_line_radius_strip_singular_grid_cmspinzerochild.md),
replace the analytic initial count by a known terminal count on
a *different* path. Predict that \(z=1\) has zero ordinary and
primitive representations at the scheduled height, and that
subtracting the two children at the split skips the entire
common zero run. Test a second construction which places an
empty endpoint outside the real range with prescribed low bits
immediately above each requested root. Price each variant with
the same adaptive queries. Track every term that is itself
equivalent to a requested bit or a different bit of the same
depth.

Use \(K=6,11\) for the all-zero address and all \(K=8,9\),
then 10 through 12, at lags zero through two for the local
construction. Check every signed root and every descendant,
with ordinary and primitive counts from the even spins and
independent primitive counts from a progression sieve. Require
agreement at every step using only the claimed residues. Test
the real endpoint, sign choice and the zero-through-one
cancellation. Check a direct reversal inside the requested
branch as a circularity control. Test whether the off-branch
parity term can be discarded, and whether fewer bits of each
individual root input suffice on unrestricted four-cell
histograms. Reject exact identities on any discrepancy. Use
small integers for all physical boundary and cost checks.

## Two paths and one known endpoint

Put \(K=166490646,\ H=2K+3,\ J=K+1\). Use signed
coordinates \(z=1\bmod4,\ z^2<2^H\), so a log address
\(Y=y\bmod2^j\) means \(z=5^y\bmod2^{j+2}\). Let
\(n_j(y)\) be the representation count at that address,
either ordinary or primitive. With the normalization of
the [forward stream](quadratic_line_radius_strip_singular_grid_cmspinzerochild.md)
write
\[
 D_j(y)=2n_j(y)-n_{j-1}(y),\qquad
 \rho_j(y)=2^{j-K}n_j(y),\qquad
 \Delta_j(y)=2^{j-K-1}D_j(y)=\rho_j(y)-\rho_{j-1}(y).
\]
Choose an anchor address \(A\) with \(n_J(A)=0\) and
a target \(T\) agreeing through level \(h\), then taking
the opposite child. Since the two differences at the split
are negatives, telescoping from the endpoint gives
\[
 \boxed{\displaystyle
 \rho_{h+1}(T)=-2\Delta_{h+1}(A)-\sum_{j=h+2}^J\Delta_j(A),
 \qquad
 \rho_m(T)=\rho_{h+1}(T)+\sum_{j=h+2}^m\Delta_j(T).}             \tag{1}
\]
The terms through level \(h\) disappear **exactly**.
The integer version of the first equality is
\[
 \boxed{\displaystyle
 n_{h+1}(T)=-D_{h+1}(A)-\sum_{j=h+2}^J 2^{j-h-2}D_j(A).}        \tag{2}
\]
The anchor contribution can be reused for any target in the
opposite child. A signed difference is still an input to these
formulas. The absolute parity information needed in that input
is identified below.

## One common anchor at the literal zero address

At \(Y=0\bmod 2^J\) only \(z=1\) is within the real range.
Here \(31\mid 2^H-1\) exactly once. Indeed \(H/5=66596259\)
is 13 modulo 31 and \(2^5=1+31\), so the binomial expansion
modulo \(31^2\) proves the assertion. Since
\((-10/31)=-1\), any solution to \(2u^2+5v^2=0\bmod31\)
has both coordinates zero modulo 31. The [even spin](quadratic_line_radius_strip_singular_grid_cmspinmark.md)
therefore gives **zero ordinary and primitive counts**.
Already at \(j=K\) the same single trace is possible, since
the stride \(2^{K+2}\) exceeds \(2^{H/2}+1\).

For the [scheduled starts](quadratic_line_radius_strip_singular_grid_cmlength.md)
\[
 w=1+(27+90v)2^{K-W-1},\qquad z_i=w+i\,2^{K-a-1},
 \qquad a=22,21,20,
\]
we have \(v_2(Y)=K-W-3\), by the order of five. Use \(A=0\)
and \(h=K-W-3\) in (1). Every requested position takes the
one child after the common zeros. Every later anchor term
belongs to the zero child, outside all requested positions.
The split itself is queried once and used twice with the
same sign in (1).

With normalized differences estimated modulo four to
absolute circular error \(2^{-52}\), round each to a multiple
of \(2^{-48}\) and accumulate modulo four. This uses 50
bits. The count error modulo two at any scheduled depth
\(K-25\le m\le J\) is at most
\[
      2^{25}\cdot2(W+4)\cdot9\cdot2^{-52},
\]
since each path has at most \(W+4\) steps, counting the split
twice in the error. The bounds are .369279 for TF40 and
.158341 for TF42, rounded up. Thus nearest-integer rounding
recovers the exact parity. Explicitly, for an unsigned residue
\(R=2^{48}\widehat\rho_m\bmod 2^{50}\) return
\(\lfloor(R+2^{b-1})/2^b\rfloor\bmod2\) with \(b=48+m-K\).

For the five lags \(22,22,21,20,20\), a root has depth
\(r=K-a-3\). Cache one common value at \(h+1\) and each
reached root. An upper bound on all requests over 24 answers is
\[
        (W+4)+\sum_a (W-a-1)+24\cdot26=6W+518.                 \tag{3}
\]
This includes the known final zero difference and charges
26 extensions even for questions that use only the root.

## Placing an empty endpoint near each root

One can move the split much later without any analytic
equidistribution estimate. For a root of depth \(r\) set
\(h=r-2\), and take
\[
       z_* = 3\cdot2^K+\big((w+2^{h+2})\bmod2^{h+3}\big),
       \qquad 5^A=z_*\bmod 2^{K+3}.                             \tag{4}
\]
The remainder is nonnegative and smaller than \(2^{h+3}\).
Then \(3\cdot2^K\le z_*<4\cdot2^K\), whereas any actual
trace has magnitude less than \(\sqrt8\cdot2^K\).
Subtracting the modulus \(8\cdot2^K\) goes beyond the
negative endpoint as well. Thus \(n_J(A)=0\) independently
of the weights. Also \(v_2(z_*-w)=h+2\), so the anchor
leaves the entire requested root at level \(h+1\).

No second long logarithm is needed on the actual starts.
Here \(w<2^{K-60}<2^{h+2}\), so the remainder in (4) is
\(w+2^{h+2}\). With the [existing log multiplier](quadratic_line_radius_strip_singular_grid_cmlength.md)
\(C=(\log(5)/4)^{-1}\),
\[
            A=Y_w+C(3\cdot2^{K-2}+2^h)\bmod2^J .
\]
Indeed in \(\log(z_*/w)\) the quadratic and higher terms
vanish at precision \(J+2\) and replacing \(1/w\) by one
changes only higher bits. Only \(J-h=a+6\le28\) bits of
\(C\) are used in this adjustment. The shifted address
is passed to the same signed-difference calculation.

Compute (2) modulo \(2^{J-h}\), with the split difference
modulo \(2^{J-h}\) and subsequent ones modulo \(2^{J-j+2}\).
From the opposite child recover each target-path residue by
\[
  n_j(T)=\frac{n_{j-1}(T)+D_j(T)}2\bmod2^{J-j+1}
                                             \quad (j\ge h+2).
\]
The previous residue and the new difference both supply
one more bit than needed after division, and the numerator
is even. Every input is at most **28 bits**. The root itself
is one step after the split. Saving each of the five root
residues and allowing all 24 questions a full extension
costs at most
\[
              \sum_a(a+6+1)+24\cdot26=764                      \tag{5}
\]
signed-difference requests. Different lags and different
parents can have very different costs per request.

## Which scalar still has to be supplied?

Reversing along the target itself would give
\(D_{m+1}(T)=n_m(T)\bmod2\). This simply requests the answer.
Formula (1) never calls that next difference under the
target being decoded. If another query later descends
through the same target, this low bit is then known.

The off-branch alternative still transfers an absolute bit
of the same depth. For \(m<J\), the anchor difference
\(D_{m+1}(A)\bmod2=n_m(A)\bmod2\) is the parity of a
different address. Terms at \(j\ge m+2\) on the anchor
have even multipliers after converting (1) to \(n_m\).
Thus the known endpoint alone cannot turn the method into
a cheap calculation of the remaining differences.

For example, at a root in (4) let \(a,b\) be the two
anchor-side counts at depth \(r\), \(c,d\) the opposite
counts, with \(a\) on the anchor and \(c\) the requested
count. The data needed for this bit reduce to
\[
 U=a+b-c-d,\quad V=a-b,\quad W=c-d\quad(\bmod4),\qquad
 P=a\bmod2.
\]
Then
\[
              \boxed{c=P+(-U-V+W)/2\bmod2.}                     \tag{6}
\]
In particular, \(W\) contains the desired count in a
difference. \(P\) can be supplied by the anchor branch's
next difference, but it is exactly another root parity.
Adding one to all four cells preserves all three integer
differences and reverses \(c\bmod2\). The total on the
whole tree can be held fixed by removing four units outside
this four-cell subtree. This is an ambiguity for general
histograms. It implies no general lower bound on a producer
that exploits the actual spin equations. At \(m=J\), the
anchor count at that depth is known zero, so the last
off-branch parity is supplied by the endpoint itself.

## Price and verification

The [24-answer schedule](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
allows 9.36804–9.74055 T4-days per answer at TF40 and
9.28450–9.62812 at TF42. Pooling the time over the whole
adaptive search gives these average ceilings, rounded down.

| Sieve | Earlier forward requests | Common-zero requests | Seconds each | Local requests | Seconds each |
|---|---:|---:|---:|---:|---:|
| TF40 | 122,008,720 | 16,521,734 | 1.1757–1.2225 | 764 | 25,426–26,437 |
| TF42 | 115,717,264 | 7,084,550 | 2.7175–2.8180 | 764 | 25,199–26,132 |

These allowances include producing the entire normalized
sum or signed integer difference. The local version selects
the last levels where an extra low bit can entail another
full parity calculation. The request count alone gives no
runtime improvement for a direct enumeration of the labels.
The same hypotheses, proof and replay, setup, physical sieve,
reserve and .002 acquisition allowance apply. The conditional
TF40 and TF42 floors still require a priced producer.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinlateanchor.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinlateanchor.py)
verified 3,502 anchors, 8,402 zero-branch answers, 186,992
local count residues and 91,760 direct circularity controls.
The wrong split sign altered 3,286 anchor residues. Dropping
the other address's bit changed 1,684 root parities.
Among all \(4^4\) four-cell settings, halving any one of
the four input moduli in (6) left 32 ambiguous input
classes out of 32. The small checks used ordinary and
primitive spin histograms, with independent progression
sieve counts for the latter. Cost **.18 M4 CPU seconds**,
.20 wall, peak RSS 22,888,448 bytes. No production powers,
large sieve, cloud, training or GPU were used.
