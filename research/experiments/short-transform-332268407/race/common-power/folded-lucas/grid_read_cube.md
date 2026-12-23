# Why the shortened scan loses primes

On the viewer's upper-left diagonal, stopping the cubic calculation at
depth 14 introduces two copies of the two-square pattern. They come
from numbers **114,791,256** and **229,582,512** lower. A single match
flips the answer. Two matches cancel. The copies flip 1,130 results
and hide 160 primes. Correcting for these shifts recovers all 939
two-square hits. After removing square multiples, the 829 remaining
positions agree with the viewer, FLINT and direct base-three tests.

[Zoomed overlay](<../../../../../figures/Shifted copies in Prime Grid.png>) ·
[Viewer](<../../../../../../Explore Prime Grid.html>) ·
[Transfer](grid_read_cube.py) · [Kernel](grid_read_cube.cpp) ·
[Correction and verification](grid_read_repair.py) · [Plot](grid_read_overlay.py)

The corrected depth-six calculation took 0.195 CPU seconds for
these 5,461 positions before removing square multiples. The direct
checks took 0.00294 CPU seconds in Python on the same run. The two
timings exclude compilation and loading the viewer. The dense method
also has a prohibitive size bound at prize scale. The first requested
coefficient remains unknown.

## The two copies on the visible grid

Starting at the center, step up and left by \(k=2,5,8,\ldots,16382\)
pixels. Each pixel reads \(n=1+32768k\), which is \(17\bmod24\).
The reflected ray repeats the same numbers. A hit means the number
of representations by one positive odd square and one positive even
square is odd. Let \(b(n)\) denote this bit, extended by zero to
negative arguments. The [two-square argument](grid_run_theta.md)
gives \(b(n)=\tau(n)/2\bmod2\) on this progression. Every prime hits.
Every composite hit contains a squared prime factor.

On this ray the depth-14 output equals
\[
    b(n)+b(n-114791256)+b(n-229582512)\pmod2 .
\]
The first copy hits 752 times, the second 558 times. They overlap at
90 positions, hence \(752+558-2\cdot90=1130\) changes.

| Step | Number | First shifted hit | Second shifted hit | Prime visible before correction |
|---:|---:|---:|---:|:---|
| 7,007 | 229,605,377 | 1 | 0 | No |
| 7,010 | 229,703,681 | 1 | 1 | Yes |

The overlay uses the shift identity proved below. It shows the two
copies of the **hit** pattern, including composite hits. For example,
the first copy at step 7,010 comes from the composite 114,912,425.
The replay executes the HTML viewer's progression sieve on the ray
and its shifted positive tails and checks each result with FLINT.
It gets the hit labels independently by factoring the numbers.

| Depth | Shifted copies | Changed answers | Primes missed | Even nonzero overlaps |
|---:|---:|---:|---:|---:|
| 13 | 6 | 1,934 | 284 | 458 |
| 14 | 2 | 1,130 | 160 | 90 |
| 15 | 0 | 0 | 0 | 0 |

The separate corrected calculation at depths five and six uses only
the grid dimensions and the series arithmetic. Both depths produced
all 5,461 hit labels exactly. Striking one progression per prime
square removed the 110 extra hits.

## Cubic steps

Use the [locator](grid_run_locator.md) over \(\mathbf F_2\), with
\(B=2^m,\ k=3j+2\), and
\[
  W(q)=\sum_{a>0,\,3\nmid a}q^{a^2}=qR(q^3),\quad
  v(W(q))=q,\quad G(w)=w/v(w),\quad
  P(q)=W^{17}(1+W^3).
\]
For odd \(m\ge3\) the desired coefficient is
\[
  X_j=[w^{Bk-16}]G(w)=[q^1]P(q)W(q)^{-Bk}.
\]
The raw input at label \(t\) is \(b(1+B(3t+2))\).
The locator's unit triangular transformation combines these inputs.

Write \(x=W(q)^3,\ y=W(q^3)\). The [theta identities](proth_eta_field.md)
give \(x(1+x)^3=y(1+y^3)(1+y)^8\), since both sides count
odd squares in \(q^3\). The polynomial \(x(1+x)^3\) has linear
coefficient one. Its unique solution with zero constant term is
\(x=1+(1+y)^3\), by substitution. Therefore
\[
 T(w)=1+(1+w^3)^{1/3},\qquad T(W(q))=W(q^3).
\]
All fractional powers of units use the branch with constant one.
Set \(x_0=w,\ x_i=T(x_{i-1}),\ r=3^s\), and take \(z_s=x_s^{1/r}\)
with leading term \(w\). At depth \(s\) use
\[
 G_s(w)=w/z_s=G(w)R(v(w)^{3r})^{-1/r}.
\]
The first ordinary difference from \(G\) has degree \(3r\).
The locator samples a much sparser set of indices.

After changing variables to \(q\), each read gains the factor
\(R(q^{3r})^{-1/r}\). The support of \(P\) is \(17\bmod24\) and that
of \(W^{-Bk}\) is \(-16\bmod24\). Only multiples of 24 in the
extra factor contribute. With \(d_i=[z^{8i}]R(z)^{-1/r}\), the raw
input becomes exactly
\[
                \sum_{i\ge0}d_i b(n-24ri) \pmod2 .
\]
At depth 14 the last possible \(i\) on the ray is four, and the
nonconstant indices are 1 and 2. Through \(i=3\) the exponent only
matters modulo 32. Since \(3^8=1\bmod32\), the first positive
indices repeat as \(1,1,3,2,1,1,2,3\) from depth one.
If the first index is \(i_s\), then \(Bk-16<24ri_s\) suffices for
the uncorrected read to be exact.

## A jump across the binary exponent

The residue of \(w^{-Bk}\omega\) gives the finite-depth read with
\[
 \omega=\frac{Q\,dw}{z_s^a\prod_{i=1}^s(1+x_i)^2},\qquad
 Q=x_0^{16}\prod_{i=1}^s(1+x_i)^2,\quad a=1.
\]
Apply Cartier to differentials, keeping \(w^{2n+1}dw\) as \(w^n dw\).
Put \(\delta=a\bmod2,\ \phi_i=x_{i-1}^3+x_i+x_i^2+x_i^3\).
The exact update is
\[
 a'=(a+\delta r)/2,\qquad
 Q'=\Lambda_{1,\ldots,1}\left(Q\,x_s^\delta\prod_i\phi_i\right).
\]
Here the section keeps odd exponents in every variable and sends each
one to \((e-1)/2\). To see the rule, take the iterated residue in
\(\phi_1,\ldots,\phi_s\) of \(Q\,dx_0\cdots dx_s/\prod_i\phi_i\).
The triangular change of variables has unit Jacobian
\(\prod_i(1+x_i)^2\), giving the displayed denominator of the
differential. Cartier commutes with this residue and the coordinate
change. Extracting the squared denominator leaves the product of
the equations once in the numerator. The additional identity
\(z_s^{-a}=z_s^{-2a'}x_s^\delta\) gives the terminal multiplier.

The exponent of \(x_0\) goes to \((e-1)/2\) for odd \(e\), or
\(e/2+1\) for even \(e\). From 16 it reaches the cycle 0, 1 in
five steps. Other exponents fit in \(0,\ldots,4\), with only 0, 1, 2
on the final axis. The joint phase of \(a\) and the first exponent
repeats after \(2\cdot3^{s-1}\) steps. For small \(s\), binary
elimination finds the first linear dependence among the full vectors
at successive periods. Reducing a monomial modulo that relation
jumps across all complete periods. After \(m\) steps, multiply by
\(w^{-k}\) and take another \(\operatorname{bitlength}(k)\) steps.
Each monomial order \(\nu=\sum e_i3^i-a\) satisfies
\(2\nu'\ge \nu-1\). Hence every remaining term has order at least
\(-1\) and only terms of order \(-1\) contribute to the residue.

The replay checked 32 literal polynomial sections, 8 comparisons
against 1,000 or 1,063 individual steps, and 379 direct fractional
series coefficients at each depth. All matched the finite calculation.

## False hits at the prize exponent

With \(m=332192807\), the fast finite outputs differ by depth.
To check them, invert the triangular transform on the first 128
labels. For 110 labels, a small prime \(p\le65535\) has valuation
one and leaves a nonsquare cofactor, which proves zero parity.
A composite label alone would be insufficient. For example the
witnesses at labels zero and one are 97 and 7. A separate small
experiment at \(m=93\) has eight verified primes among the same
128 labels. All six depths miss \(1+65\cdot2^{93}\) at label 21.

| Depth | Period rank | First approximate bit | Ones in 504 scans | Errors on 110 zeros | Primes kept at \(m=93\) |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 0 | 0 | 0 | 0 |
| 2 | 0 | 0 | 0 | 0 | 0 |
| 3 | 7 | 1 | 259 | 46 | 3 |
| 4 | 17 | 0 | 259 | 50 | 2 |
| 5 | 69 | 0 | 267 | 62 | 6 |
| 6 | 238 | 1 | 270 | 54 | 2 |

At depth six the jump and scheduled reads took about 0.70 CPU
seconds. Every run of the [adaptive decoder](grid_run_trigger.py)
returned no proposal. The [separate square check](grid_read_square.md)
reduced the original first expansion to 1,690 unknown terms. A
modified expansion has 1,532. The shifted-copy correction below
targets the original series.

## Canceling every shifted copy at once

Set \(h=q^r,\ X=W(h),\ U=X+X^4\) and let \(\Pi_8\) keep exponents
divisible by eight without renumbering them. Set \(c=7\) for even
\(s\), \(c=5\) for odd \(s\), so \(-1/r=c\bmod8\). In
\((X/h)^{-1/r}\) take out the eighth power \((X/h)^{-1/r-c}\).
Among terms of \(X^c\) with exponent \(c\bmod8\), each square
must be odd. Indeed the binary weights are either 1 and 4, or
1, 2 and 4. Matching the low three bits forces each selected
square to be odd in succession. This gives
\[
 H=\Pi_8 (X/h)^{-1/r}=(X/h)^{-1/r}(1+X^3)^c.
\]
Since \(G(X)=X/h\), the required correction is the unit \(C_s\) with
\[
 C_s(w^3)^8=G(w)^{1/r}(1+w^3)^{-c}.
\]
Multiplying \(G_s\) by \(C_s(x_s^{24})\) gives \(H C_s(X^{24})=1\)
after projection of the extra factor. Up to the largest query \(Bk-16\)
we only need \(C_s\) through degree \(L=\lfloor(Bk-16)/(24r)\rfloor\).

For fast construction write \(F(w)^8=G(w)(1+w^3)\). This eighth
root exists because \(U/h\) has support on multiples of 24.
Using \(G(w)^3/G(T(w))=1+T(w)+T(w)^2\) gives
\[
 F(w)^3=(1+T(w))F(T(w)),\qquad
 C_s(w^3)=F(w)^{1/r}(1+w^3)^{-(c+1/r)/8}.
\]
The recursion for \(F\) triples the lowest degree each time.
The replay builds the correction using low bits of \(3^s\) only.
After three Cartier steps the added factor becomes \(C_s(x_s^3)\).
The implementation packs each terminal polynomial into a bit string.
After all \(m\) steps it substitutes \(w=W(q)\), including the
derivative \(W'(q)\), to read the coefficient of \(q^{k-1}dq\)
directly. This extracts the whole raw diagonal without inverting
a dense triangular matrix.

The correction is minimal in number of terms among polynomials in
\(X\) that cancel **all projected displacements** through this cutoff.
Indeed each monomial \(X^b\) in such a polynomial contributes
\[
 \Pi_8\big((X/h)^{-1/r}X^b\big)=
 \begin{cases}
    H X^b & b=0\bmod8,\\
    H X^{b+6} & c=5,\ b=2\bmod8,\\
    0 & \text{otherwise}.
 \end{cases}
\]
Reduce \(b+c\) modulo eight by pulling out eighth powers. In the
second case the only choice in \(X^7\) is an odd square for weights
1 and 4 and an even square for weight 2, producing \(U^5X^8\).
The other cases follow by matching the same residues.
The powers of \(X^8\) have distinct leading orders. Thus each
nonzero correction coefficient requires its own monomial. This
argument allows shortcuts exploiting cancellations in a specific
requested scalar.

## Scaling limit

Interval arithmetic gives sufficient uncorrected depths of 209,590,335
for the first read and 209,590,340 for every scheduled or adaptive
read. The following smaller depths use exactly calculated corrections.
The table counts nonconstant terms. Only the corrections were built
at these large depths.

| Scope | Depth | Degree allowance | Terms |
|---|---:|---:|---:|
| First | 209,590,334 | 1 | 1 |
| First | 209,590,329 | 253 | 118 |
| First | 209,590,324 | 61,615 | 30,118 |
| All | 209,590,339 | 4 | 2 |
| All | 209,590,334 | 1,093 | 523 |
| All | 209,590,329 | 265,762 | 133,026 |

For any choice of depth, this dense implementation handles
\(5^{s-1}\) inner slots and a correction precision of \(L+1\).
Writing \(M=\max(5^{s-1},L+1)\) gives
\[
 \frac{Bk-16}{72} < (L+1)3^{s-1}
 \le M^{\log(15)/\log(5)} .
\]
At \(k=191897\) this already forces \(\log_2 M>197427549\).
Even a one-bit-per-slot allocation is infeasible. Independent
checks also found growing [matrix ranks](grid_read_tensor.md)
and [terminal control complexity](grid_read_period.md). The
[modular norm](grid_read_modular.md) and
[conjugate projection](grid_read_direct.md) checks leave a direct
method for the specific scalar open.

## Replay

Use the offline environment in this directory. The Python scripts
compile their native helpers in a temporary folder.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_read_cube.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_read_repair.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with matplotlib==3.11.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_read_overlay.py
~~~
