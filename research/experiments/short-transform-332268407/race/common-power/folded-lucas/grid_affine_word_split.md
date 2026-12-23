# A split weighted square for the 100-million-digit grid

The [new kernel](grid_affine_word_split.cpp) used **0.62 single-core CPU
seconds per full-size update** on the Apple M4 in two paired comparisons.
On the same inputs the [previous radix-64 kernel](grid_affine_word_radix64.md)
took 1.30 to 1.44 seconds. Every output digit and parity correction count
agreed. An independent integer identity verified two successive full-size
updates on a third input.

| Length | Base b | Shift s | Trials | Previous CPU s | Split CPU s | Ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 262,144 | 913408 | 32 | 7 | 0.014689 | 0.007658 | 1.918× |
| 262,144 | 913408 | 131072 | 7 | 0.015007 | 0.007556 | 1.986× |
| 16,777,216 | 913408 | 32 | 2 | 1.443796 | 0.619649 | 2.330× |
| 16,777,216 | 923648 | 3501088 | 2 | 1.298375 | 0.617346 | 2.103× |

The [replay](grid_affine_word_split.py) alternates execution order, uses
identical random inputs for the two kernels in each trial and reports
medians. These short timings include setup, allocation, both transforms,
squaring, multiplication by three, parity and carries. They measure the
effect of the new transform and the [new carry routine](grid_affine_word_carry.md)
together. Full-size inputs are test states on the first survivor and
the [modeled halfway candidate](grid_affine_word_bands.md#what-the-extra-screen-buys).

At 0.619649 seconds per step, the first candidate's 332,204,005-step
Euler chain would still take about 6.52 CPU years if that rate held.
The [two-digit target](grid_affine_word_orientation.md) saves six of
these steps. The [dense batching limits](grid_affine_word_allocation.md)
use a separate model of device writes. The CPU timings do not establish a
GPU speedup.

## Removing the rounding from the transform

Let \(D\) be a power of two from 64 to \(2^{24}\), with \(32\mid s\),
\(0\le s\le D/2\), and \(N=1+b^D2^s\). In the
[weighted representation](grid_affine_word_shifts.md#two-transforms-and-one-extra-bit)
let \(e(i)=\lceil si/D\rceil\) and \(W_i=b^i2^{e(i)}\). Use the same field
\(P=2^{64}-2^{32}+1\) and root
\(\lambda=4882691093261110209^{32\cdot2^{24}/D}\bmod P\) as in the
radix-64 calculation. The order of \(\lambda\) is \(6D\), and
\(\lambda^{D/32}=2\). With \(q=s/32\) the desired transform is
\[
 F(k)=\sum_i x_i 2^{e(i)}\lambda^{(3-q+6k)i}.
\]

Split the index i into base-eight digits from the most significant
end, using a final radix of two or four if needed. Write
\(i=\sum_\ell t_\ell m_\ell\), where \(m_\ell\) is the place value of
digit \(t_\ell\). Define
\[
 \delta_i=e(i)-\sum_\ell\left\lfloor\frac{s t_\ell m_\ell}{D}\right\rfloor
 =\left\lceil\frac{\sum_\ell(s t_\ell m_\ell\bmod D)}{D}\right\rceil.
\]
Each summand in the ceiling numerator lies in \([0,D)\), so
\(0\le\delta_i\le8\). Put the missing factor \(2^{\delta_i}\) into the
input digit before transforming. Store the sums of remainders for the
top and bottom halves of the index separately. At full size this needs
only two arrays of 4,096 32-bit entries.

After the inverse transform the normalization and missing factor are
removed together. For \(r=\log_2 D+\delta_i\le32\) and
\(u=y\bmod2^r\), use
\[
 y/2^r=\lfloor y/2^r\rfloor-u(2^{32}-1)2^{32-r}\pmod P.
\]
This follows by subtracting \(uP\) before dividing and takes one
modular subtraction after the shifts and product.

## Sharing the coefficients

Suppose A frequency classes have been separated so far. In class K
write \(k=K+A(j+Rk')\), where \(0\le K<A\), \(R\) is the next radix
and \(0\le j<R\). For \(m=D/(AR)\), the part of the input index
at this node is \(a+tm\), with \(0\le a<m\). The contribution of
digit t to the twist and frequency factors is
\[
 \underbrace{\lambda^{(3+6K)tm-(stm\bmod D)/32}}_{C_{K,t}}
 \ \cdot\ \big(\lambda^{6D/R}\big)^{tj}.
\]
The term containing \(k'\) drops out by the order of \(\lambda\).
The first factor incorporates the local floor above and is independent
of a. Thus all m short transforms in this node share the same \(R-1\)
nontrivial coefficients. The second factor is an ordinary short
transform with root \(2^{24}\) for R = 8 or its corresponding power
for the shorter final radix. Descend into class \(K+Aj\) with AR
classes. On the way back, reverse the frequency order of each short
transform and multiply by the reciprocal first factors.

The remaining lookup is split at the power of eight B for which
\(D/B\le4096\) first holds. Write \(K=L+BH\). Tabulate the seven
values for L and a separate table of \(\lambda^{6BHtm}\) for H
where needed. At full size there are 17,553 entries of 14 words each,
including reciprocals. The two coefficient tables and rounding data
occupy 1,998,704 bytes. The main state, transform and parity buffers
use 64, 128 and 8 MiB respectively. The native chain reuses the
tables and buffers across its steps.

This is the same weighted forward transform, pointwise square and
inverse as the earlier calculation. The coefficient bound and
diagonal parity lift apply unchanged. Since s is even, positions i
and \(i+D/2\) have identical rounding gaps. The parity calculation
uses their XOR whenever the gap is below \(D/2\). The signed carry
routine returns exactly the balanced digits for \(X^2\) or \(3X^2\).

## Checking dense full-size states without a second transform

For a small odd prime c coprime to \(2bN\), choose \(h_i\) as the
centered residue of \(W_i^{-1}\bmod c\), including \(h_0=1\).
With \(B_i=W_{i+1}/W_i\), take
\[
 x_i=(B_i h_{i+1}-h_i)/c .
\]
These are integers and satisfy \(|x_i|\le B_i/2\) since \(c<b\).
They telescope to \(cX=h_D W_D-1=-h_D-1\bmod N\). This constructs a
dense test input with a small exact description for every shift.

Start with numerator \(v=-h_D-1\) and denominator \(u=c\).
For a step with multiplier a, replace \((v,u)\) by \((av^2,u^2)\).
To check the final state Y let \(d_i=uy_i-[i=0]v\). The verifier finds
candidate carries by rounding \(d_i/B_i\) and checks every equality
\[
 d_0-c_{D-1}=B_0 c_0,\qquad
 d_i+c_{i-1}=B_i c_i\quad (1\le i<D).
\]
Here \(c_i\) denote carries. These equalities imply \(uY-v=c_{D-1}N\)
exactly. All checks use signed 64-bit integers in bounded chunks.
The verifier constructs widths by ceiling differences separately from
the native gap recurrence.

* At \(b=923648\), \(s=3501088\), \(c=23\), two successive updates
  with multipliers 3 and 1 passed in 1.211868 CPU seconds combined.
* At \(b=913408\), \(s=32\), \(c=659\), one update with multiplier
  3 passed in 0.604942 CPU seconds.
* At \(b=1046528\), \(s=D/2\), the original repeating-pair identity
  passed. This input required 2,774,293 parity corrections.
* All 504 reduced squares and 6,549 steps across eight complete
  Proth tests agreed with GMP. Five full reduced schedules also passed
  through the reusable chain. Thirteen four-step chains covered all
  lengths \(2^6,\ldots,2^{18}\) against the previous kernel. A separate
  Clang undefined-behavior sanitizer run passed 128 schedule cases.

The [replay](grid_affine_word_split.py) defaults to reduced tests.
For the full checks run the command below.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_split.py --full
~~~
