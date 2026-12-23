# A shared ternary shift giving the exact prime count

For any subset of the [50,331,648 grid entries](grid_return_supply.md),
one coefficient modulo \(3^{17}=129140163\) gives its exact prime
count. The same added exponent works on every row and column. It has
one nonzero trit per block, at offset **58,844,871** in blocks of
length **268,435,456**. The full-size count is unknown. The direct
coefficient calculation still uses a large modular power per label.

[Replay](grid_return_binom.py) · [Earlier two-binomial identity](proth_interval_fastcarry.md)

## One coefficient for any subset

Use \(m=332192810,\ H=2^{360}-1,\ n=1+2^m d\), with d from the grid.
Set
\[
 t=110731054,\quad S=H2^t,\quad L=2^{m-t}=2^{221461756},
 \quad C=2^{28},\quad J=209590585.
\]
Let \(a_n\) be the smallest power of two with \(a_n n>3^J\). Define
\[
 \beta_n=\frac{2n-1}{a_n n},\qquad
 \gamma=-\frac{3^{C-J}}{3^C-1},\qquad W=1+X,\qquad
 G=(W^\gamma-1)\sum_{n\text{ selected}}W^{\beta_n}.
\]
Expand the powers as binomial series over the 3-adic integers.
The trits of \(\gamma\) follow from the geometric series with ratio
\(3^C\). If P is the number of selected primes, **for every \(j\ge1\)**
\[
 [X^{3^{Sj-16}}]G\equiv P\, [j\equiv L/2\bmod L]\pmod{3^{17}} .
\]
At \(j=L/2\), the trit position before the 16-place adjustment is
exactly \(H2^{m-1}\). Taking the least residue gives P, since even
the unscreened grid has fewer than \(3^{17}\) entries.

## Why only prime labels contribute

The [cycle bound](grid_return_cycle.md) gives two-part at most
\(2^t\) in the order of 3 at every composite. Indeed \(d<2^{353}\),
\(t+1=\lceil(m+353)/3\rceil\) and \(2(t+1)\le m\). With
\(U=2^{t+1}\), a proper factor \(1+Ua\) would force its cofactor
to be \(1+Ub\). Then \(a+b\ge U\) since \(U^2\mid n-1\), and
\(ab\ge U-1\), giving \(n\ge1+U^3\). This exceeds every n in the
grid. Lifting at odd prime powers preserves the order's two-part.

Thus \(3^S\) has odd order on composites and can never reach
\(-1\). At primes, 3 is a nonsquare, and its order is \(2^m\)
times a divisor of d. Since \(d\mid H\), the order of \(3^S\)
is exactly L. The required sign occurs just at \(L/2\bmod L\).

## Making one translation work on the whole grid

Apply the [two-cut identity](proth_interval_fastcarry.md#two-aligned-cuts)
with \(e=Sj,\ B=3^e,\ r=17,\ R=3^{32},\ D=3^C-1,\ z=3^{C-J}\)
and scale \(a_n\). The denominator of the first exponent varies
dyadically to keep the shift fixed. The endpoint size bounds give
\[
 n<3^{J-34},\quad 4R<3^{34}<a_n\le2^{408},\qquad
 3^J<a_n n<2\cdot3^J.
\]
Therefore \(3\mid z,\ D\mid B-1\), and \(B\equiv2n-1\pmod{a_n}\)
by \(v_2(B-1)\ge t+2\). Also \(B>R(2n-1)\). The added low block
\(y=z(B-1)/D\) satisfies \(B/(a_n n)<y<3B/(a_n n)\), since
\[
 \frac{y a_n n}{B}
 =\frac{a_n n}{3^J}\frac{1-1/B}{1-3^{-C}}.
\]

For clarity put \(b=2n-1,\ Q=a_n n,\ h=[-b/B]_Q\) using least
residues. The low block of \(\beta_n\) is \(A=(Bh+b)/Q\).
With \(M=B/R\), crossing a cut at \(iM>A\) requires
\(iQ-Rh>0\) congruent to R modulo \(a_n\). The first possibility R
forces \(i=R,\ h=Q-1\) since Q is prime to three. This is exactly
\(B=-1\bmod n\) and then \(B-A=(B-b)/Q<y\). The next possibility
is at least \(R+a_n>5R\), too far to cross.

The [factorial reduction](proth_interval_fastcarry.md#reduction-to-the-short-tops)
drops the low \(\log_3 M\) trits of both tops. The binomial lower
argument becomes \(3^{16}\). On a miss the reduced tops agree modulo
\(3^{33}\). On a hit the first top is \(-1+R/Q\) and the second
is one larger modulo \(3^{33}\). Pascal's identity makes the
difference \(1\bmod3^{17}\). This proves the coefficient formula.

## A limit on extrapolating the zero prefix

If \(P>0\), any fixed homogeneous linear recurrence from the start
reproducing these sampled coefficients through the first hit needs
order at least \(L/2=2^{221461755}\). The first \(L/2-1\) values are
zero and the next one is nonzero. Over the entire stream the exact
order is L by the same argument on the gaps and the period-L
recurrence. Both statements hold over the ring modulo \(3^{17}\),
including when P is a multiple of three. For \(P=0\) the stream is
identically zero. Computing just the desired index directly remains
open.

## Checks

The replay read 624 trit differences directly from rational tops
at precision one on six small batches. At full 17-trit precision,
with \(m=110,\ k=36,\ t=70,\ d=1,7,13,37,73\), it evaluated both
reduced binomials separately. The six sums at positions
\(1,L/2-1,L/2,L/2+1,L,3L/2\) were **0, 0, 2, 0, 0, 2**. FLINT
independently identified the two primes.

For the [100,000,019-digit composite](grid_return_supply.md#a-full-size-false-lead)
the scale is \(a_n=2^{347}\). The replay verified that \(1331864399\)
divides n and that \(3^{665932199}=1\) modulo this divisor. Its odd
return forces a zero contribution at every sampled index independently
of the general bound.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_binom.py
~~~
