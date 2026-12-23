# Producing the quadratic checkpoint using sparse reductions

At **2,097,146 bits**, five folds after a scalar square averaged
**3.14 ms per step** in the median trial. The original FLINT
square and remainder averaged **7.40 ms**, a **2.36×** ratio.
Three folds with paired Gaussian coordinates averaged 3.24 ms.
These measurements are for consecutive squarings on reduced labels.
At 100,000,001 decimal digits, the
[checkpoint schedule](grid_parallel_pelldiskmidnineproof.md#generating-and-saving-the-residue)
still takes 239,374,213 steps to save and **332,192,809** to finish.
Full-size throughput and discovery odds remain unmeasured.

[Implementation and replay](grid_parallel_pelldiskmidproduce.py) ·
[Candidate family](grid_parallel_pelldiskmidnine.md)

## Five scalar folds

Take \(u=q/2,\ t=2^u,\ Q=t^2,\ \ell=1+10j,\ d=5\ell^2-2\).
The monic multiple
\[
             P=5N=Q^2-(4\ell t-d)Q+5
\]
lets the producer use a power-of-two split. Keep a signed scalar
\(|v|<2Q^2\). Square v once, then repeat five times
\[
 z=z_0+Q^2 h\quad(0\le z_0<Q^2),\qquad
 z\longleftarrow z_0-5h+Q(4\ell t h-dh).
\]
Each fold subtracts \(hP\) and uses shifts, additions and small
multipliers. At the largest j, \(\ell\) and d fit in 31 and 63 bits.
For a positive adjustment, double and fold once. For a negative
adjustment, add P when the scalar is odd and halve. At a checkpoint
take the ordinary nonnegative remainder modulo N.

## Three paired folds

Set
\[
 H=Q-2\ell t-1,\quad L=\ell t-2,\quad M=H-iL,\quad g=5\ell^2-4.
\]
With the [known coordinates](grid_parallel_pelldiskmidnine.md#forcing-an-odd-coordinate),
\(M=(1+2i)(a+ib)\), giving \(H^2+L^2=5N\).
Require \(\gcd(g,L)=1\). This holds on the entire screened list by
[the previous check](grid_parallel_pelldiskmidnine.md#what-the-screen-establishes)
since \(2L=g-\ell(5\ell-2t)\) and \(\gcd(g,2\ell)=1\).
The identity \(\ell^2H=L(L+4-2\ell^2)-g\) gives \(\gcd(H,L)=1\)
and hence \(\gcd(L,N)=1\). Map i to \(H/L\bmod N\). Its square is
\(-1\bmod N\), and the map kills M.

Keep \(x+iy\) with both coordinate magnitudes below \(2Q\).
One square uses two products, \((x+y)(x-y)\) and \(2xy\).
For each of three folds write the current value as
\(z=z_0+Q(h+ik)\), taking remainders in \([0,Q)\) separately, and use
\[
 z\longleftarrow z_0+(h+ik)\big((2+i)\ell t+1-2i\big).
\]
This subtracts \((h+ik)M\). Double and fold once for a positive
adjustment. To halve, add \(((x\bmod2)+i(y\bmod2))M\) first.
H is odd, L even and \(H+L<Q\), preserving the coordinate bound.

Recover the ordinary scalar at a checkpoint with an inverse modulo g,
which fits in **63 bits**. Put
\[
 R=\ell^2L+H(L+4-2\ell^2)
  =\ell t^3+(2-4\ell^2)t^2+(5\ell^3-5\ell)t-2.
\]
Then \(RL-gH=5\ell^2 N\). Choose
\(c=-5\ell^2 y L^{-1}\bmod g\), taking zero for \(g=1\), and return
\[
                 \frac{gx+Ry+cN}{g}\bmod N .
\]
Multiplying the numerator by L gives
\(g(Lx+Hy)+(5\ell^2y+cL)N\). Thus the division is exact since
\(\gcd(L,g)=1\), and multiplying the quotient by L gives
\(Lx+Hy\bmod N\). This works even when g shares a divisor with N.
The replay covers such a case at \(q=350,\ j=204\).

## Uniform magnitude bounds

The code requires \(u\ge5\,\mathrm{bitlength}(4\ell)+5\).
Thus \(t>32(4\ell)^5\) and \(\delta=4\ell/t<1/8\).
Write D for the splitting power, \(Q^2\) or Q respectively.
For either fold the multiplier of the high part has absolute value
or row sum below \(\delta D\). For the scalar it is
\(4\ell t^3-dt^2-5\), positive and below \(4\ell t^3\).
For the pair the row sum is \(3\ell t-1\).
A bound of \(BD\) on each coordinate becomes at most
\((1+\delta(B+1))D\) after one fold, including signed floor division.

Immediately after a square, \(B\le cD\) with \(c=4\) scalar
or \(c=8\) paired. After m folds, the normalized bound is at most
\[
   1+\frac{2\delta}{1-\delta}+cD\delta^m < 2
\]
since \(cD\delta^m\le 8(4\ell)^5/t<1/4\) for \(m=5\) scalar
or \(m=3\) paired. After doubling just one fold gives \(1+5\delta<2\).
In a near-linear multiplication model the two half-width products
still have the same order of cost as one full-width product.

## Replay and timing

The scalar producer matched independent Python integer powers for
all 317 supported checkpoint triples in the
[reduced test set](grid_parallel_pelldiskmidnineproof.md#reduced-checks).
The paired producer matched all 313 nonsingular triples. The four
singular controls belong to two composite labels. The independent
verifier and FLINT confirmed three successful checkpoints on one
prime. An additional 1,048 signed pair cases tested the coordinate
bounds, adjustment rules and decoding against direct modular arithmetic.

Each timing uses \(j=2^{27}-1\), the same initial residue and the
same number of consecutive squarings in all implementations.
Values are median CPU microseconds per step over three runs.
FLINT and direct GMP each square and take a remainder at every step.
GMP powmod uses a single call with exponent \(2^{\mathrm{steps}}\),
including its internal setup. Initial conversion, final decoding and
comparisons are outside the timers. A replay used 3.54 CPU seconds.

| Bits of N | Steps | FLINT | GMP powmod | Direct GMP | Five scalar folds | Three paired folds |
|---:|---:|---:|---:|---:|---:|---:|
| 8,186 | 128 | 8.27 | 7.13 | 8.10 | 5.46 | 5.02 |
| 32,762 | 64 | 71.83 | 55.22 | 68.53 | 22.44 | 21.39 |
| 131,066 | 32 | 430.87 | 408.69 | 503.88 | 146.78 | 133.87 |
| 524,282 | 16 | 1,730.38 | 2,075.69 | 2,450.25 | 606.87 | 687.44 |
| 2,097,146 | 8 | 7,403.50 | 13,244.63 | 12,349.75 | 3,137.62 | 3,236.50 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidproduce.py
~~~
