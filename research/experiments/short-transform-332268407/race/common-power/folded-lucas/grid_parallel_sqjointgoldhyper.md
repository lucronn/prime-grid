# A single hyperbola sweep for the entire short prefix

One affine line per denominator block suffices to recover **all 4,194,304
integer theta coefficients** in the [sparse progression](grid_parallel_sqjointgoldhold.md).
This is an algorithm and a bound on its work. I ran the complete calculation
on 689 smaller labels. At prize size I proved a zero contribution from two
classes of denominators and bounded the remaining work. The large coefficients
are still unknown. [Replay](grid_parallel_sqjointgoldhyper.py)

Running this algorithm separately on the [463,436 screened positions](grid_parallel_sqjointgoldcube.md)
would use over 463,435.98 times as many tangent blocks as one shared sweep.
The shared calculation itself needs over \(2^{111848088}\) blocks, each
involving large integers. The block ratio compares two implementations of
the divisor calculation. Direct primality testing was substantially faster
on the controls.

## From the coefficient to a thin strip

Put
\[
 a=105852409,\quad b=167772092,\quad P=3^a,\quad
 H=2\cdot3^{(a-1)/2},\quad Q=H^2=4P/3,\quad W=2^{22},
\]
\[
 A=1+4P(3\cdot2^b+1),\quad m_i=A+6Qi,\quad
 B=m_{W-1},\quad S=6(W-1).
\]
All labels are one modulo Q and five modulo eight. For each smaller divisor
d of a label, with \(e=m_i/d>d\), add
\[
                  \chi(d)(e^2-d^2)/24
\]
to its output. This is an integer since both factors are coprime to six.
There are no square labels and \(\chi(e)=-\chi(d)\) for \(\chi=(-8/\cdot)\).
Consequently the output is exactly \(G_{(m_i-5)/8}=-T(m_i)/24\) by the
[theta identity](grid_parallel_sqjointgoldeta.md).

Let \(U=\lceil A^{1/3}\rceil+4S\) and \(T_*=\lfloor\sqrt B\rfloor\).
Ignore d divisible by two or three. Below U solve
\(i=-A(6Q)^{-1}\bmod d\) once per d and visit its indices below W,
requiring \(d<e\). This includes d equal to one. For \(U\le d\le T_*\)
group d by residue modulo H. At each start d in a group take
\[
 \ell=\min\left(\lfloor d/U\rfloor,1+\lfloor(T_*-d)/H\rfloor\right),
 \qquad d_x=d+Hx,\quad 0\le x<\ell.
\]
Advance the start by \(H\ell\). This combines the
[affine inverse](proth_eta_columns.md) and
[rational tangent](grid_parallel_sqpadiccount.md) approaches.

## A single line for all possible pairs in a block

Write \(\rho=d^{-1}\bmod Q,\ \lambda=-\rho^2\bmod H\). Since
\(H^2=Q\), the inverse of \(d_x\) is \(\rho+H\lambda x\bmod Q\).
The next block reuses the same slope and advances the inverse by
\(H\lambda\ell\). Any pair in this strip thus has
\[
 e=\rho+H\lambda x+Qz,\qquad
 g(x)\le z\le g(x)+S/d_x,\qquad
 g(x)=\frac{A/d_x-\rho-H\lambda x}{Q}.
\]
Center at \(c=(\ell-1)/2\) and take
\[
 \alpha=-g'(c)=\frac{A/d_c^2+\lambda}{H}.
\]
Find a reduced continued-fraction convergent \(u/w\) with
\(1\le w\le2\ell,\ |u-w\alpha|\le1/(2\ell)\). The last convergent
within the denominator bound works by the next-denominator error estimate,
including the exact case.

For \(C=wg(c)+uc\), the difference \(wz+ux-C\) is the sum of
\[
 (u-w\alpha)(x-c),\qquad
 \frac{wA(x-c)^2}{d_c^2 d_x},\qquad w(z-g(x)).
\]
The first lies strictly between \(-1/4\) and \(1/4\). The other two
are nonnegative with sum at most
\[
 \frac{A\ell^3}{2d^3}+\frac{2\ell S}{d}
 \le \tfrac12(A/U^3+4S/U)\le\tfrac12.
\]
The final inequality follows from \(A\le(U-4S)^3\). Therefore every
hit lies on the same line
\[
                     wz+ux=\lfloor C+3/4\rfloor=J .
\]
All quantities can be evaluated by integer arithmetic even for half-integer c.

Take \(x_0=Ju^{-1}\bmod w\), dropping the block if \(x_0\ge\ell\).
For \(x=x_0+wt\), the factors are
\[
 d'=d+Hx_0+Hwt,\quad
 e'=\rho+H\lambda x_0+Q(J-ux_0)/w-H(Hu-w\lambda)t .
\]
The polynomial \(F(t)=(d'e'-A)/Q\) has integer coefficients. In
particular \(Q\mid d'e'-A\) for every integer t and its leading
coefficient is \(-w(Hu-w\lambda)\). This is nonzero since
\(w\le2\ell<H\) and \(\lambda\) is a unit modulo H.

To find the allowed t first require \(0\le F(t)\le S\). Replace F by
\(S-F\) if needed for a positive leading coefficient. For the resulting
\(f t^2+g t+h\), with \(\Delta=g^2-4fh\), this becomes
\[
                    \Delta\le (2ft+g)^2\le\Delta+4fS.
\]
Two integer square roots give at most two intervals. Clip to
\(0\le t\le\lfloor(\ell-1-x_0)/w\rfloor\). Require the original
\(F(t)=0\bmod6\) and \(d'<e'\), returning index \(F(t)/6\).
Every emitted pair is an exact factorization and the partition of d
prevents duplications.

## Work at the target size

For one sweep let \(J_*=\lfloor T_*/U\rfloor\). The number N of
tangent blocks obeys
\[
 (U/3-1)\log J_*\le N
       \le (U/3+1+H)(1+\log J_*).
\]
To prove this sum \(1/\lfloor d/U\rfloor\) over all eligible d from
U to \(T_*\). Each complete interval of U integers has between
\(U/3-1\) and \(U/3+1\) entries coprime to six. Comparing the resulting
harmonic sums with integrals gives the lower bound above and the
upper bound without the H term.

In one block the weights sum to at most one. If the block is uncut
and the floors run from j to k, the loss from one is at most
\(1-j/k\le\log(k/j)\). These logarithms telescope or leave gaps
along each residue class. Thus the total loss per class is at most
\(\log J_*+1\), including a clipped final block. There are at most H
classes. This proves the claimed bounds.

Interval arithmetic gives, both for the shared sweep and for **every**
individual one-label sweep,
\[
       111848088.4435565 <\log_2 N<111848088.4435566 .
\]
The replay uses the unrounded bounds for the ratio quoted above. Each
block takes one continued-fraction search, one modular inverse for the
line when needed and at most two integer square roots. The initial scan
has fewer than U denominator slots.

Even before checking the final residue modulo six, the quadratic intervals
enumerate at most \((S+1)2^{16}B^{1/4}\) hits. They give divisors of
the \(S+1\) integers \(A+Qj\) for \(0\le j\le S\), and each pair occurs
at most once since d and the integer z determine its line position.
For \(p\ge16\) use \(e+1\le p^{e/4}\). At the six smaller primes use
\(e+1\le4\cdot2^{e/4}\), checked through e equal to six and then by
steps of four. Thus even \(2^{12}B^{1/4}\) bounds each divisor count.
The replay verifies that this enumeration bound with the looser constant
is below \(N/2^{27000000}\). It also bounds the visits to indices in
the direct scan below U by the same divisor argument.

## Two zero contributions at full size

For \(d=\pm1\bmod H\), a pair with \(de=m_i\) satisfies
\(d+e=\pm2\bmod Q\) by the inverse formula. If \(P/9\le d<\sqrt{m_i}\)
then \(d+e\ge Q-2\), hence
\[
 de\ge d(Q-2-d)\ge(P/9)(Q-2-P/9)>B .
\]
Here \(\sqrt B<P/2\) and the quadratic is increasing on this interval.
This excludes over \(2^{83886046}\) denominator slots **per sign and
label**, a vanishing fraction of the complete range. It removes no
candidate.

## Reduced checks

The starting offsets used \(b=\max(1,\operatorname{bitlength}(P)-8)\).
All coefficients matched an independent multiplicative divisor formula
from FLINT factorizations. At a equal to five and seven they also agreed
with direct theta multiplication. The congruence test matched FLINT on
all 689 labels including 83 primes. Times are CPU milliseconds in one
low-priority run, including the direct denominator scan in the shared time.

| a | W | Primes | Initial d | Blocks | Pairs from blocks | Shared | FLINT primality |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 1 | 0 | 6 | 15 | 0 | 0.062 | 0.001 |
| 7 | 4 | 1 | 49 | 110 | 2 | 0.231 | 0.002 |
| 9 | 12 | 4 | 192 | 576 | 17 | 1.193 | 0.003 |
| 11 | 32 | 6 | 680 | 2,721 | 31 | 5.609 | 0.004 |
| 13 | 128 | 11 | 2,813 | 13,170 | 161 | 28.130 | 0.017 |
| 15 | 512 | 61 | 11,565 | 62,594 | 778 | 145.764 | 0.074 |

At a equal to 11, 32 separate calls used 65,721 blocks and 134.553 ms,
about 24 times the shared time. Another 120 blocks at powers 27, 63,
111 and 255 had planted hits at the first, last or a random interior
slot, with up to 132 bits in the block length. The calculation recovered
all planted pairs and verified every emitted product.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointgoldhyper.py
~~~
