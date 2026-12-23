# Pricing the shrinking binary products

## Protocol · 2026-12-19

Take the [winning-vector decoder](quadratic_line_radius_strip_singular_descent.md)
at its maximum \(J=34359806586\). Test whether one local
day is credible after receipt of the vector. Avoid the
largest general products by exploiting the dyadic form
of the branch weights. Give a schedule for exact packed
binary products and a finite-memory fallback.

* Derive the high masks using only the previous choices.
  Test a shifted-XOR circuit for the first four splits,
  including every path, both sibling ratios, actual
  products and correlations against direct binary polynomial
  arithmetic. Vary the precision around powers of two.
  Include asymmetric tails, the top single bit and all
  ones. Reject on any mismatch.
* Time only small, single-threaded examples of packed
  shifts and GMP integer multiplication with guard bits.
  Verify the packing with a separate carryless control.
  Model the same arithmetic at several larger block sizes,
  charging all block pairs and intermediate buffers. State
  the scaling assumption and break-even rates separately.
  No full tile, production vector, GPU, downloads or cloud.

The first four-shift circuit passed its checks. A
squarefree monomial calculation then gave \(1,3,9,27,81,
243,729\) shifted terms for the successive multiplication
maps. Derive the count for every level, check fresh paths
through split eight and restart the ordinary decoder there.
Use the same 64 KiB operand length as the small multiplier
timing. Include an exact tail-block accumulation check.

## High masks from the branch history

At split \(i\) write \(D_i=2^{i-1}\), \(r_i\) for the
current representative, \(t_i=2D_i-r_i\). Use the
[signed descent](quadratic_line_radius_strip_singular_descent.md)
in its local series variable \(Y\). Let \(Z_i\) be its
high mask \(Y^{t_i}U_i\), let \(b_i\) be the selected
bit (one for high) and put
\[
 \beta_i=Z_i+1+b_i,\quad P_0=W_1=1,\quad
 P_i=P_{i-1}\beta_i,\quad W_{i+1}=P_{i-1}(1+\beta_i).
\]
Here \(P_i\) multiplies polynomials in the **same**
formal variable \(Y\) at every level. It supplies the
normalized inverse after removal of its leading power.
For \(a_i=(r_{i+1}-1)/2,\ a_0=0\), the exact identities
are
\[
 \begin{aligned}
 P_i&=Y^{a_i}I_{i+1},&
 W_{i+1}&=Y^{2^i-1-a_i}R_{i+1},\\
 P_{i-1}W_i&=Y^{D_i-1},&
 Z_i+Z_i^2&=Y W_i^2 .
 \end{aligned}
\]
Indeed \(I_i=1/R_i\) and
\(Z_i+Z_i^2=Y^{t_i}R_i^2\). The initial identities
hold at \(i=1\) for \(P_0,W_1\). The two choices in the
descent give
\[
 I_{i+1}=Y^{-b_it_i}I_i\beta_i,\qquad
 R_{i+1}=Y^{-(1-b_i)t_i}I_i(1+\beta_i).
\]
Use \(a_i=a_{i-1}+b_it_i\) and
\(t_i=2D_i-1-2a_{i-1}\) for the induction. Consequently
\[
 \begin{split}
 Z_i(Y)&=Z_i(Y^2)+Y W_i(Y^2),\\
 \beta_i(Y)&=\beta_i(Y^2)+Y W_i(Y^2).
 \end{split}
\]
As a check, if \(E_j\) is the sum of \(Y^u\) over
exponents of binary weight \(j\), then \(Z_1=E_1\)
and \(Z_2=E_2+b_1 E_1\). Splitting off the least
set bit of each exponent proves the second identity.

## Applying a mask using only shifted XORs

At a desired split \(l\), let \(H=\lfloor J/D_l\rfloor\),
\(h=\operatorname{bits}(H)\). For the reversed functional
\(F=\sum_{j=0}^H p_jY^{H-j}\) we need just
\(FZ_l\bmod Y^{H+1}\). Its coefficient at \(H\) selects
the next branch. Add \(F\) for low, then extract degrees
\(H-2j\) as usual.

Store one packed vector for each subset of the first
\(l-1\) variables. At argument \(T\) it stands for
\[
                  F\prod_{i\in S}\beta_i(T)\bmod Y^{H+1}.
\]
At \(T=Y^{2^h}\) each variable is its constant term
\(1+b_i\), so each initial vector is zero or \(F\).
The accumulator for \(F Z_l(T)\) starts at zero. Descend
from \(j=h-1\) to zero, setting \(X=Y^{2^j}\) and
changing the argument from \(X^2\) to \(X\).

1. Add \(X F W_l(X^2)\) to the accumulator, from
   the two subset entries for \(P_{l-2}\) and
   \(P_{l-1}\), or from \(F\) if \(l=1\).
2. Change the subset variables in **decreasing**
   order \(i=l-1,\ldots,1\). For each destination
   containing \(i\), drop that variable, multiply
   its lower-variable subset by \(W_i\) at the
   old argument, and add the result shifted by
   \(2^j\). Keep the already changed higher variables
   as spectator indices. A term with extra power
   \(e\) in the old argument therefore uses total
   shift \((2e+1)2^j\).

Each update reads only entries lacking \(i\), so it
can overwrite the destinations in place. Skip step 2
at \(j=0\) for an ordinary product. All actions use
nonnegative powers and permit truncation after each
operation. The [integer replay](quadratic_line_radius_strip_singular_price.py)
implements exactly this order.

### Counting the terms

For an arbitrary lower monomial \(M\) in variables
through \(i-1\), write \(T\) for the common argument
of those variables. Since
\(\beta_i(1+\beta_i)=T W_i^2\) and
\(P_{i-1}W_i=T^{D_i-1}\), multiplication on the
two possible inputs reduces to

| Multiplier | Input \(M\) | Input \(M\beta_i\) |
| --- | --- | --- |
| \(P_i\) | \(\beta_i P_{i-1}M\) | \(\beta_i P_{i-1}M+T^{D_i}W_i M\) |
| \(W_{i+1}\) | \(P_{i-1}M+\beta_i P_{i-1}M\) | \(T^{D_i}W_i M\) |

The summands in a two-term entry have distinct
membership of \(i\). Both maps therefore have
\(3^i\) output terms over all \(2^i\) input monomials,
by induction from one at \(i=0\). This is a count
for this representation. Specializations may cancel
further terms. With \(s=l-1\) subset variables the
whole update costs at most
\[
           \sum_{i=1}^s 2^{s-i}3^{i-1}=3^s-2^s
\]
shifted additions per argument bit, plus at most two
for the high-mask accumulator. All masks are determined
by the path. No integer products of long operands
are used on these splits.

### Restarting the smaller products

After eight branches, run only the subset update with
\(F=1\) through all bits, including \(j=0\). Use
\(\lfloor J/512\rfloor+256\) bits so either leading
power through 255 can be removed. Read \(P_8\) from
the full subset and \(W_9=P_7+P_8\) by XOR. Shift
them down by \(a_8\) and \(255-a_8\) respectively.
This supplies \(I_9,R_9\) through \(\lfloor J/512\rfloor\),
the required precision for split nine. Subsequent
levels use the original ratios and correlations.
The last split uses only its high dot product.

## Packed schedule

One logical byte of shift work means one destination
byte updated by one shifted source. Actual memory
traffic includes reads and writes, boundary-word
handling and temporary storage. Charge each update
at the full vector width, even if the shift truncates
most of the result. At level \(l\) with \(s=l-1\)
the count is
\[
 (h-1)(3^s-2^s)+(1+[s>0])h+2^s+4
\]
width passes. The last terms cover initialization,
reversal, zeroing the accumulator, possible addition of
the identity and alternate-bit extraction. Charge
\(h(3^8-2^8)+2^8+3\) passes at the restart width,
using its own \(h\).

Pack the functional in the empty-subset slot and
reverse it in place. Use one separate accumulator.
Each shifted update can read two adjacent source
words, combine their nonoverlapping portions and
XOR into one destination word. Zero-fill boundaries
and mask the final word. After selection, write the
smaller functional back into the released subset space.
The largest packed vector allocation is **8,589,951,648
bytes** at split one, including the original vector and
accumulator. Allow alignment, code and operating-system
space separately. At the eighth split 128 subset vectors
plus the accumulator fit in under 4.04 GiB. The restart
needs just over 2 GiB. The replay uses small Python
integers to verify the algebra. The memory counts assume
streamed native word operations at full width.

The remaining 18 truncated products have maximum
operand length about 16 MiB. Use **64 KiB** blocks,
each with \(2^{19}\) binary coefficients. Expand one
bit per unsigned 32-bit lane, increasing degree in
little-endian order, and multiply the two resulting
2 MiB integers by GMP. Every coefficient of the
ordinary integer convolution is at most \(2^{19}\),
so there is no carry between lanes. Pack the low
bit of each result lane. This yields the exact 128 KiB
binary product. The two integer operands and product
use 8 MiB plus packing temporaries and GMP workspace.
The [reference multiplier](quadratic_line_radius_strip_singular_price.py)
uses the 64-bit GMP limb ABI on the local Apple M4.

For each requested width \(w\), pad the final blocks
with zeros, \(q=\lceil w/2^{19}\rceil\). Accumulate
the pairs \(i+j<q\) by XOR into blocks \(i+j,i+j+1\)
within the requested length. Mask the final byte.
This gives \(q(q+1)/2\) products including small
tail pairs. In total it gives **55,780** calls at
the actual timed operand length. The former 1,026
pairs used operands 1,024 times as long.

## Price and uncertainty

Two small M4 measurements timed only the source
unpack, GMP multiplication and low-bit repack on
independent dense operands. Both used the same seed.

| Binary bytes per operand | First elapsed seconds | Second elapsed seconds |
| ---: | ---: | ---: |
| 4,096 | .00196 | .00285 |
| 16,384 | .01085 | .01396 |
| 65,536 | .05683 | .08934 |

At the slower 64 KiB rate the 55,780 products alone
would take about 4,983 seconds. The same-size projection
assumes a sustained repetition rate and excludes
accumulating the calls. Two cached, aligned 1 MiB
shifted XOR controls gave 3.21 and 1.68 logical GiB/s.
A separate 17-bit shift using two passes through a
temporary gave 5.76 logical GiB/s. These short timings
vary with scheduling and cache state. They do not
measure the full multi-gigabyte passes.

For sensitivity assume **.25 logical GiB/s** including
word handling, **.25 seconds** per 64 KiB pair including
accumulation, and six hours for all other decoder work
including setup, restart handling, late dilations,
data movement and validation. The following switch
points use the same assumptions and the maximum \(J\).

| Initial shift-only splits | Logical GiB | Packed pairs | Total seconds, rounded up |
| ---: | ---: | ---: | ---: |
| 6 | 2,901.01 | 878,440 | 252,815 |
| 7 | 4,412.44 | 220,774 | 94,444 |
| 8 | 6,649.13 | 55,780 | 62,142 |
| 9 | 9,931.11 | 14,242 | 64,885 |

At eight splits this is **17.27 hours**. At the
assumed product charge and reserve the required
sustained shift rate is just over .1307468 logical
GiB/s. A one-day allocation is plausible at these
rates. The next decisive measurement is a sustained
streamed shift loop with the actual mix of offsets
and a working set larger than cache, followed by a
complete decoder replay if the input becomes available.
No production-scale timing or hardware guarantee follows
from this calculation.

The [prior annual model](quadratic_line_radius_strip_singular_descent.md)
still has a conditional floor .500198216063 under
Dirichlet GRH if the exact scalar and vector inputs
arrive in time. At the full one-day allocation this
leaves 16,144,112–17,158,332 seconds for \(50S+V\)
after 1 ms per planned visit, a 75-day reserve and
90.23–101.97 modeled T4-days for the certificate and
independent replay. Input generation and transfer
through delivery remain charged to \(S,V\). Their
costs remain open. There is no prime enrichment
estimate, training or inference in this decoder test.

## Controls

The preliminary four-level circuit matched 240
path/precision cases. The general recurrence checked
all map sizes through eight variables, then 272 cases
including fresh eight-step paths at widths 3, 33,
255 and 513. All 4,608 shifted products and 222,720
selected correlation bits matched direct carryless
multiplication or dot products. Both reconstructed
ratios agreed in every case. Forty small GMP products
matched direct carryless arithmetic, and 72 assembled
block products passed, including all ones, partial
bytes and both sides of a block boundary. The larger
sample checks also compared the first and last 256
bits against independent arithmetic.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_price.py
~~~

The preliminary circuit, symbolic action count,
general replay and additional block checks used
.29, .16, .83 and .18 CPU seconds, .34, .18, 1.31
and .28 elapsed seconds. Total **1.46 CPU seconds**,
2.11 summed elapsed seconds and 75,464,704 bytes
peak RSS. No production tile, large vector, GPU
or cloud runs.
