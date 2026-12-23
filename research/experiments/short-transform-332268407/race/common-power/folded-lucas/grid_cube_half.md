# A half-precision solve for one grid parity

For the [leading eigenvalue calculation](grid_cube_pole.md), a pair of
eigenvectors through degree \(K-1\) determines the normalized eigenvalue
\(U\) through degree \(2K-1\). For one offset-zero parity, the correction
uses two weighted matrix products and a scalar product. The matrix
entries still require the higher precision.

[Replay](grid_cube_half.py) · [Reference series](grid_cube_pole.bits)

## Stationary quotient

Write \(A=M,\ B=N/W\) for the integral matrices. The exact vectors satisfy
\[
 Y=Bv,\quad AY=U v,\quad J=L A,\quad J B=U L,\quad L_0=v_0=1 .
\]
Use the same letters for their truncations modulo \(W^K\), padded with
zeros. Put \(D=L v\), a unit since \(v(0)\) is the first basis vector.
Then
\[
 U=\frac{J B v+L A Y+J Y}{D}\pmod {W^{2K}} .
\]
Indeed, expand \(J B v+L A Y+J Y+U L v\) around the exact vectors.
The constant term and all four first variations vanish by the displayed
equations in characteristic two. Each remaining term contains at least
two errors of order \(K\). This works in finite truncations and at every
fixed precision of the infinite transfer, since output row \(i\) costs
at least \(i\) powers of \(W\).

## Reading the bit directly

Let \(u=U\bmod W^K,\ n=2K-1,\ \tau=\sum_{i\ge0}W^{2^i}\).
Define \(h=\tau u^{-n-1}/D\bmod W^K\), and truncate
\(L'=hL,\ J'=hJ\) modulo \(W^K\). The requested parity equals
\[
 [W^n]\tau U^{-n} =
 [W^n]\big(\tau u^{-n}+J' B v+L' A Y+u L' v\big).
\]
The first-order expansion in \(U+u\) is exact through degree \(n\)
because \(n\) is odd and \(2K>n\). Substitute the stationary quotient.
Truncating both weighted rows is valid because they multiply
\(Bv+Y\) and \(AY+u v\), respectively, each of order at least \(K\).
The term \(J'Y\) drops out at degree \(n\) since both factors have
degree below \(K\).

## Checks and scope

Direct normalized iteration of \(A B\) and its transpose at precision
32 supplied both sets of vectors. The replay truncates these to each
\(K=1,\ldots,32\). All 32 bits matched the stored reference series.
The correction changed 13 answers. The quotient matched all 1,056
coefficient comparisons across the 32 overlapping prefixes, through
degree 63 at the largest width. The run took 0.088 CPU seconds on one
low-priority thread.

The calculation trades a longer vector solve for two shorter ones and
high-precision contractions. A speedup at larger widths remains unmeasured.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_cube_half.py
~~~
