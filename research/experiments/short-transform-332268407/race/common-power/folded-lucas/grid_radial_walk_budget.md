# Selecting candidates when all 62 rows share one random start

With the [saved step and screen](grid_radial_seed.md), fix any sequence
of [walk moves](grid_radial_walk.py) before drawing the start. Give the
selector those moves, the wrap indicators and all trial division through
100 million. Even with free screening, a 50% chance requires at least
**407,159 proposals** under the information model below. At 320 GB/s the
specified dense-residue implementation covers at most **734** distinct
positions in a year outside an exceptional set of probability below
\(2^{-262}\). The annual chance of selecting a prime is below **0.090137%**.

The randomness here is a uniform start \(Z_0\) and the selector's own
coins. The calculation applies before revealing \(Z_0\). It gives an
upper bound for this selection and storage model. The discovery
probability of the particular realized grid remains unknown.
[Arithmetic and finite controls](grid_radial_walk_budget.py)

## What the selector learns

Set \(N=332192810,\ X=2^N,\ P_x=\prod_{p\le x}p,\ D=P_{65536}/2\).
The verified product q has \(u=110852886\) bits and \(F=216697\)
different 512-bit prime factors. The 62 saved coefficients
\(2qk_i\bmod 2D\) are distinct. Each uniquely determines
\(c_i=(k_i-K)\bmod D\), because \(\gcd(q,D)=1\). Put
\[
 K=\lceil X/(2q)\rceil,\quad
 R'=2qD\left\lfloor\frac{255K}{2qD}\right\rfloor,\quad M=R'/D .
\]
Since \(R'>255X/(2q)-2qD>64X/q\) and \(D<2^{94026}\),
\[
 R'>2^{221339930},\qquad M>2^{221245904}.
\]
With fixed shifts \(0\le s_i<M,\ s_0=0\), write
\[
 k_i=K+c_i+D((Z_0+s_i)\bmod M),\qquad n_{i,a}=1+2qak_i.
\]
Each scale \(a\le2^{35}\) divides the least common multiple of 1
through 70. Every label exceeds X. Positions ruled out by the saved
screen can be discarded for free.

Give the selector q, every scale, coefficient, move and shift, and all
the bits \([Z_0+s_i\ge M]\). These bits partition \([0,M)\) into at
most 62 intervals because \(s_0=0\). Within each one all \(k_i\) are
affine functions of \(Z_0\) with slope D. Discard intervals shorter
than \(M/2^{100}\), charging their combined probability
\(\epsilon\le62\cdot2^{-100}<2^{-94}\) once.

Allow adaptive queries of any \(k_i\) modulo integers whose **joint**
lcm with D is \(T\le2^b\), where \(b\le150000000\). The selector may
compute arbitrary functions of these answers. A tested proposal
returns a prime or composite bit. The selector's input excludes the
absolute start, full multipliers and intermediate residues of the
tests, which would supply additional information.

Fix the coins and simulate the path answering composite to each test,
truncating at the query and proposal budgets. Every possible first
success occurs on this list. Condition on the wrap interval and
congruences on that simulated path. A query modulo m fixes \(Z_0\)
modulo \(m/\gcd(m,D)\). The Chinese remainder theorem leaves one
class modulo \(T/D\), since each successive query is determined by
earlier answers. Before any unit checks there are at least
\[
 \ell\ge \left\lfloor R'/(2^{100}T)\right\rfloor
       \ge 2^{221339930-100-b}
\]
equally likely starts on every retained transcript.

## A bound for one proposal

A label follows a progression of step \(S=2qaT<X\) on this class.
A nonreduced progression consists entirely of composites. In a
reduced class, apply Brun–Titchmarsh on the interval of length
\(\ell S\) starting one below the first label. For \(C(n)=n/\varphi(n)\)
the per-proposal probability is bounded by
\[
 \rho=\frac{2V(1+2^{-492})}{(221339930-100-b)\log 2},\qquad
 V\ge C(2T).
\]
Indeed \(C(S)\le C(q)C(2T)\), all primes dividing a divide \(2D\),
and \(C(q)<1+2^{-492}\).
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

For a cutoff x give the exact remainders modulo \(T=P_x/2\). For
arbitrary adaptive queries use \(Q=P_{10^8}\) and the
[primorial comparison](grid_radial_forecast.md#limits-of-selecting-from-additional-remainders).
Match missing primes of Q with extra primes in \(2T\) above \(10^8\).
Each exchange increases the product and reduces C. Unmatched extras
have product at most \(2^{150000001}/Q\) when all missing primes
have been paired. Since \(Q\ge2^{144251802}\), a valid upper bound is
\[
 V=C(Q)\exp\!\left(\frac{5748199\log 2}{(10^8-1)\log(10^8)}\right).
\]

The probability of any nonunit \(k_i\) is at most
\(\delta=62F2^{-511}<2^{-487}\) because \(q\mid M\) and
\(\gcd(q,D)=1\). Thus even conditional on passing every unit check,
r proposals have hit probability at most \((r\rho+\epsilon)/(1-\delta)\).
This union bound allows arbitrary dependence across rows. The final
column uses the unrounded upper bounds.

| Free remainders | b | Minimum \(\log_2\ell\) | Upper bound per proposal | Proposals needed for 50% |
|---|---:|---:|---:|---:|
| Through 65,536 | 94,026 | 221,245,804 | \(2.576709\cdot10^{-7}\) | 1,940,461 |
| Through 262,144 | 377,192 | 220,962,638 | \(2.902114\cdot10^{-7}\) | 1,722,883 |
| Through 1,048,576 | 1,510,927 | 219,828,903 | \(3.241017\cdot10^{-7}\) | 1,542,726 |
| Through 100 million | 144,251,802 | 77,088,028 | \(1.228024\cdot10^{-6}\) | 407,159 |
| Adaptive | 150,000,000 | 71,339,830 | \(1.329845\cdot10^{-6}\) | 375,984 |

## How much can the moduli share?

Fix two distinct positions \((i,a),(j,b)\) and one wrap interval.
Write \(x=n_{i,a}, y=n_{j,b}\). Their common divisors divide the
constant
\[
 \Delta=bx-ay=b-a+2qab(k_i-k_j).
\]
In the same row this equals \(b-a\ne0\). In different rows
\(k_i\ne k_j\) because the saved residues are distinct, and
\(2qab>|b-a|\). Thus \(0<|\Delta|<2^{N+81}\), using \(2qk_i<512X\)
and \(ab\le2^{70}\).

For screened survivors every common divisor d is coprime to D.
A divisor of x is also coprime to \(2qa\), so d fixes at most one
residue of \(Z_0\bmod d\). The probability over the original uniform
start of being in this interval with d dividing both labels is at
most \(1/d+1/M\). Summing only possible divisors, then enlarging the
positive sums, bounds the risk of a gcd at least \(2^{4096}\) by
\[
 2^{-409.6}\sigma_{-0.9}(|\Delta|)+2\sqrt{|\Delta|}/M
\]
per interval and pair. Here \(\sigma_{-0.9}(m)=\sum_{d\mid m}d^{-0.9}\).
The first term uses \(d^{-1}\le2^{-409.6}d^{-0.9}\) above the cutoff.
The second counts divisors in complementary pairs.

For \(z=2^{28}\), the Euler product and an integral give
\[
 \begin{aligned}
 \log \sigma_{-0.9}(|\Delta|)
 &\le \sum_{p\mid\Delta}\frac1{p^{0.9}-1}\\
 &\le 10(z^{0.1}-1)+\frac{1.25}{1-2^{-0.9}}
                  +\frac{N+81}{28(z^{0.9}-1)}.
 \end{aligned}
\]
For small primes split off \(p^{-0.9}\), bound the rest by
\(p^{-1.8}/(1-2^{-0.9})\), and integrate from 1 to z and from 1 to
infinity respectively. The last term allows at most \((N+81)/28\)
larger primes. The resulting base-two logarithm is below 90.378.
Even charging all \(62\binom{57074844}{2}\) interval and address
combinations gives total risk \(\eta<2^{-262}\) for the surviving
pairs. This bound holds before the selector examines any congruences.

## Writing the shared powers

The [dense traffic model](grid_radial_common_budget.md#cost-of-writing-residues)
charges one full-width write per binary squaring after the first 64
along each label's path. Give all reads, multiplication, screening,
storage capacity and proof replay for free. A 365-day year at
320 GB/s allows \(8\cdot320\cdot10^9\cdot365\cdot86400\) bits.
[NVIDIA T4](https://www.nvidia.com/en-us/data-center/tesla-t4/)

For the [signed detector](grid_radial_subset.md), the powers by
\(q/r\) and r together require at least \(u-2\) binary squarings.
Charging only those stages gives 110,852,820 paid writes. For the
full walk construction let B be the product of the 61 denominators.
After shifting the smallest row correction to zero the common
exponent is \(Bk_j-d_j\), where \(B\ge2^{63\cdot61}\),
\(k_j\ge2^{N-u-1}\), and \(0\le d_j<2^{97936}\).
Its binary powering plus the two later powers requires at least N
squarings. Charge \(N-64=332192746\) writes, even allowing the
remaining corrections for free. These charges describe explicit
binary chains with dense writes. Shorter chains or a different
representation require a separate cost calculation.

Consider the first r distinct surviving proposals. Outside the gcd
exception, a write covering any s of them has width at least
\[
 sN-4096\binom{s}{2}\ \ge\ s\bigl(N-4096(r-1)/2\bigr)
\]
even using their least common multiple. At each prime the exponent
lost from the product to the lcm is at most the sum of pairwise
minimum exponents. Summing over writes, even with different groupings,
gives at least \(w(rN-4096\binom r2)\) bits for w paid writes per
label. Products alone give \(wrN\). The first r exceeding the annual
budget rules out covering any larger number too.

| Charged stages | Product limit | Lcm limit |
|---|---:|---:|
| Full | 731 | 734 |
| Only the q-power | 2,192 | 2,222 |

Cap the simulated failure path at the corresponding limit, then add
the exceptional probability once. For products the annual bound is
\((r\rho+\epsilon)/(1-\delta)\), and for lcms it is
\((r\rho+\epsilon+\eta)/(1-\delta)\).

| Free remainders | Product, full | Product, q only | Lcm, full | Lcm, q only |
|---|---:|---:|---:|---:|
| Through 65,536 | 0.018836% | 0.056482% | 0.018914% | 0.057255% |
| Through 262,144 | 0.021215% | 0.063615% | 0.021302% | 0.064485% |
| Through 1,048,576 | 0.023692% | 0.071044% | 0.023790% | 0.072016% |
| Through 100 million | 0.089769% | 0.269183% | 0.090137% | 0.272867% |
| Adaptive | 0.097212% | 0.291502% | 0.097611% | 0.295492% |

## Replay

The script verifies both saved hashes and row distinctness, reconstructs
q, and uses 160-bit Arb intervals. A small exhaustive check of three
wrap intervals gave 24 adaptive transcripts, 234 large-gcd pairs and
242 divisor incidences. Each transcript matched its predicted progression.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_walk_budget.py
~~~
