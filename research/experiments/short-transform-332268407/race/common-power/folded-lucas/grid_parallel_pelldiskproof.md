# Six transforms for a proof step on the disk grid

One full-width signed update on the [disk progression](grid_parallel_pelldisk.py)
matched an independent GMP calculation bit for bit. The new plan needs
three forward and three inverse transforms per step after setup. The
maximum cost of generating the proof and independently checking a saved
witness is **420,053,516 updates**. A single T4 would have to average
under **75.076 ms per update** to allow time for candidate selection.
GPU throughput for this plan is unmeasured. The full-width experiment
tested one update on a synthetic input state. Primality remains open.

[Replay](grid_parallel_pelldiskproof.py) · [Native products](grid_parallel_pelldiskproof.cpp) · [Field arithmetic](grid_gold_transform.hpp)

## Short multiplier and signed update

Write \(m=332192808,\ q=330095656,\ C=2^q,\ B=2^{q/2}\) and
\[
   a=z+(1+15t)2^{m-q},\qquad N=1+aC,\qquad 0\le t<71582789.
\]
The constructed z is odd, divisible by 15 and has 1,479,417 bits.
Thus a is odd and \(a<2^b,\ b=2097182\). The grid has \(N=17\bmod120\).
Represent a residue x by signed v with \(v=xC\bmod N,\ |v|<N\).
For a multiplier \(c\in\{1,3\}\), compute
\[
 \begin{aligned}
 |v| &= x_0+B x_1,\qquad 0\le x_0<B,\\
 hC+r &= x_0^2+2B x_0x_1,\qquad 0\le r<C,\\
 g&=x_1^2-ar,\qquad Y=c(h+g).
 \end{aligned}
\]
Then \(CY=c(v^2-rN)\), so Y represents \(cx^2\bmod N\).
For normalization take
\[
   \lfloor Y/C\rfloor=D a+d,\qquad 0\le d<a,\qquad
   v'=(Y\bmod C)+Cd-D=Y-DN.
\]
Subtract N once if \(v'\ge N\). Since \(|v|\le aC\) and \(r<C\),
\(-3aC<Y\le3a^2 C\). Thus \(-3\le D\le3a\) and
\(-3a\le v'\le N+1\) before the subtraction. This restores the
signed invariant. The quotient and remainder by a use at most
\(2b+2=4194366\) bits in the dividend magnitude.

The implementation keeps the transforms of a and \(x_1\) for the final
product. Transform \(x_0,x_1\), invert their square and cross product
to obtain h and r, transform r, then invert the difference giving g.
Apply the two in the cross term and c after recovering integer products.

For comparison the replay also tests a seven-transform construction
using another signed scale \(R=J^2,\ J=2^s,\ A=(N-1)/J\le J/16\).
For \(|v|=u+Jw,\ 0\le u<J\), compute
\[
 cu^2=J s_1+s_0,\quad 2cuw-As_0+s_1=J z_1+z_0,\quad
 y=cw^2-Az_0+z_1 ,
\]
using least nonnegative remainders. Then
\(Ry=cv^2-(s_0+Jz_0)N\) and \(-N<y<N\). The square of u fits
modulo \(2R-1\) before scaling by c. Both other results fit centered
since \(w\le A,\ s_1<3J\) and \(6AJ+3J<R-1\) on the tested sizes.
After precomputing the spectrum of A this needs the four forward
transforms of \(u,w,s_0,z_0\) and three inverse transforms. This
count describes the formula. The replay checks it by direct modular
arithmetic and uses actual transforms for the six-transform version.

## Exact coefficient range

The [radix-two code](grid_gold_transform.hpp) uses
\(p=2^{64}-2^{32}+1\), unsigned digits below \(2^{20}\), and length
\(L=2^{24}\). The replay checks primality of p and the order of
\(7^{(p-1)/L}\). The maximum digit counts are

| Value | Digits |
|---|---:|
| \(x_0\) | 8,252,392 |
| \(x_1\) | 8,357,251 |
| a | 104,860 |
| r | 16,504,783 |

The longest square has at most 16,714,501 coefficients, and ar has
at most 16,609,642. Both fit L without wrapping. Every coefficient of
the first two output products and of \(x_1^2\) is at most
\(8357251(2^{20}-1)^2=9188877124325311875<p/2\). The subtracted
product has nonnegative coefficients bounded by
\(104860(2^{20}-1)^2\). Their difference therefore fits the centered
range, including at the actual prize dimensions. Keeping c outside
the field arithmetic is important to this bound.

## Proof and shorter independent check

Three is a quadratic nonresidue at every prime label by quadratic
reciprocity. Start at \(3C\bmod N\) and apply the update with
\(c=3^{\text{bit}}\) for every bit after the leading one of
\((N-1)/2\). The target is \(-C\bmod N\). At a passing label the
order of three modulo every prime divisor contains \(2^q>\sqrt N\),
proving primality.

Save the canonical witness \(w=3^{(N-1)/2^s}\bmod N\) from this
chain, converting out of signed representation by
\(C^{-1}=-a\bmod N\). Use \(s=87860681\). An independent checker
accepts if \(w^{2^{s-1}}=-1\bmod N\). This check applies to arbitrary
supplied residues by the [odd-multiplier descent](suffix.md).
Indeed q is one modulo three and a is odd, excluding a cube for
\(a2^q\). With four descent rounds and \(h=4s-q=21347068\), its two
sufficient inequalities read
\[
 h\ge 6+9b=18874644,\qquad
 4(h-1-2b)=68610812\ge q-3s+b+2=68610797 .
\]
Hence every prime divisor forced to be one modulo \(2^s\) equals N.
The [independent verifier](suffix.py) uses 87,860,680 squarings.
Generating through the actual target costs up to 332,192,836 updates
including the prefix. Both counts exclude setup, conversions and I/O.

## Experiments and budget

At \(q=400,\ z=15,\ m=408,\ 0\le t<64\), the two signed scales and
ordinary powering agreed at all 26,551 intermediate states. Both
the direct test and the shortened verifier agreed with FLINT on
each label. The two primes occurred at \(t=33,50\). All 140
additional signed boundary and random checks passed.

At \(t=71582788\) the replay used the actual z and \(c=3\) on a
dense negative state drawn reproducibly using GMP seed 20261219.
A single update took 4.873 CPU seconds including the initial transform
of a. A direct GMP square followed by the independent reduction
\(3(\lfloor v^2/C\rfloor-a(v^2\bmod C))\bmod N\) took 1.829 CPU
seconds. The two canonical outputs agreed. Their SHA-256 over
minimal unsigned little-endian bytes was
`da582feef70b5278be575796c053e283acc5efee8ac4f2cbcfd9f2111745a446`.

One read and write per 64-bit element per transform at 320 GB/s
would consume 24.47 days for one maximum chain and independent check.
That traffic model omits intermediate stages, pointwise products,
normalization and setup. The [measured T4 plans](../../broad-screen/cuda/summary.json)
used 9M Mersenne FFTs at 6.68992 and 7.26190 ms per checked step.
If a six-transform update took three times each of those rates, the
proof and repeat would take 97.57 and 105.92 days respectively.
The corresponding remaining annual budgets are 0.323 and 0.313
seconds per original index for all shared work. Those scenarios
require benchmarking the different 16M integer transform. Finding a
candidate from the disk sum remains a separate computational cost.

Use the following command in this directory. Omitting the final
flag runs only the reduced tests, construction and cost checks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskproof.py --full
~~~
