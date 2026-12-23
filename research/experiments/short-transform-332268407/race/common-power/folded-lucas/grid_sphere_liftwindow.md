# What survives truncation of a Prime Grid diagonal?

Five steps up and left from **110,000,017** reach **110,163,857**.
The [viewer](<../../../../../../Explore Prime Grid.html>)
marks just the two endpoints prime, in both halves. On a 365-bit
affine grid built on these six addresses, **only the last candidate
is prime**. Every shorter Newton expansion missed it. A specially
chosen base retained it even at degree zero, but constructing that
base took the missing exponentiation. [Replay](grid_sphere_liftwindow.py)

The same problem affects the [shared Euler calculation](grid_sphere_liftpower.md).
For one common random base on the fixed grid, **all** truncations
before a prime's own index miss that prime, simultaneously across
all positions, with failure probability below \(2^{-166096330}\).
A separate bound on interpolating the intermediate powers rules
out a small fixed coefficient ring even with the original base 3.
These results leave direct extraction of the final count open.

## The actual diagonal

Use [shortlift](grid_sphere_shortlift.md) with \(r=180\), small-prime
cutoff 31, upper address 218,000,000, depth 127, 16 ternary digits,
\(\beta=v=1\) and shift 41. Its affine rule is \(N_a=A+Da\).
Use the addresses \(a_i=110000017+32768i\), \(0\le i\le5\). Put
\(B=N_{a_0}\), \(C=32768D\), \(p=N_{a_5}\). FLINT checked all six
candidates independently. For a base b, set
\[
 X=b^{(B-1)/2},\qquad z=b^{C/2},\qquad
 E_k=1+X\sum_{j=0}^k\binom5j(z-1)^j\pmod p .
\]

| Base | Degree 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| 3 | 20896 | 57264 | 58680 | 23081 | 18084 | 0 |
| \(3^{(p-1)/2^{181}}\) | 0 | 0 | 0 | 0 | 0 | 0 |

The table shows the low 16 bits of the canonical residues. The
replay checks exact equality to zero separately. The second base
uses a 184-bit odd exponent followed by 180 squarings. These are
the same two parts of the original Euler test at p.

## Why changing the base costs so much

On the fixed prize grid let \(r=166096403,\ v=1\), use the original
two progressions of step \(C=6D\), and write
\[
 N_a=1+2^{r+1}h_a,\qquad h_a=h_0+2^{10}3^{16}a.
\]
Every \(h_a\) is odd and coprime to three because \(N_a=2\bmod3\).
Consequently \(\gcd(h_a,C/2)=1\). At a prime \(p=N_a\) and a
quadratic nonresidue b,
\[
 z=1\quad\Longleftrightarrow\quad b^{2^r}=-1\bmod p .
\]
Indeed the order of b has two-part \(2^{r+1}\), and its odd
part divides \(h_a\). For uniform nonresidue b, z is uniform on
the subgroup of order \(h_a>2^{r+3}\). This follows by writing b
as a fixed nonresidue times a uniform square.

At index \(i>k\) the truncated Euler remainder is correct exactly
when
\[
             z^i-\sum_{j=0}^k\binom ij(z-1)^j=0\bmod p .
\]
This monic polynomial has at most i roots. At \(k=i-1\) its
only root is one. Earlier degrees can have extra roots. The replay
checked all 60,248 nonresidues at 64 smaller primes, covering 389
degrees and 73 other matching ratios, counted separately by degree.

Draw one common \(u\) uniformly from \([0,2^{2r+4+65})\) and set
\(b=3u^2\). At any prime p, each residue of u has probability
below \(2/p\). Charging \(u=0\bmod p\) as failure as well, at
most \(2(i+1)/h_a\) probability is lost for one k. With
\(m=5715127\) prime addresses and \(L=18000000\) terms per
progression, the union bound is
\[
       2mL(L+1)2^{-r-3}<2^{-166096330}.
\]
This bound concerns the random base. The actual base 3 was tested
on the reduced diagonal. At composite labels a truncated answer
could also introduce spurious hits.

For an odd common exponent e, replacing 3 by \(3^e\) forces
\(z=1\) for **every possible nonresidue** in each hypothetical
prime group precisely when every \(h_a\mid e\). This uses an
element of full order for necessity. A specific base could have
smaller order. Since each prime power dividing an \(h_a\) strikes
just one residue class of a, its occurrences beyond the first are
at most the interval length divided by that prime power, rounded
down. Summing valuations gives
\[
 \operatorname{lcm}_a h_a\ \ge\
    \frac{\prod_a h_a}{(218000000-110000000)!}.
\]
Even this forcing exponent needs over **118.65 TB** in dense binary,
before computing a power. A fortuitous \(3^{2^r}=-1\bmod N_a\)
would certify that candidate immediately by the
[proper-divisor test](grid_sphere_bandrotate.md#why-the-scalar-test-is-exact).

## Interpolating the intermediate powers

Consider \(y_j(a)=3^{2^j}\bmod N_a\). These are the common
right-to-left binary powers for the intercept and step. Give each
state its own rational function \(P(a)/Q(a)\), in the basis
\(\binom{a-Y}k,\ Y=110000000,\ 0\le k\le d<m\), with integer
coefficients. Denominators must be units at each address. A dense
rectangular format uses \(h_P,h_Q\) magnitude bits per coefficient,
\(h=h_P+h_Q\), so costs \((d+1)h\) bits. A constant denominator
one can be omitted. This tests lifting small finite differences to
represent the true modular powers. A ring that represents only an
output statistic requires a different analysis.

Set \(T=2r+4=332192810,\ B_*=T+30\). Assume \(\gcd(A,D)=1\),
as otherwise the common factor already rejects the grid.
Distinct labels are pairwise coprime. Their common divisor must
divide the address difference, which is below Y, whereas their
prime divisors exceed Y. Write \(M=\prod_a N_a>2^{mT}\).

* At the first pixel \(a_0=Y+17\), each integer value has magnitude
  below \(2^{h+17}\) by the sum of binomial coefficients.
* Substitute \(a_*=-A/D\) and clear both polynomials by \(D^d d!\).
  Each cleared value has magnitude below \(2^{h+dB_*}\). In the
  kth term use \(k\) factors \(A+D(Y+i)<2^{T+1}\), \(d-k\)
  factors D and \(d!/k!\le2^{23d}\). The clearing factor is a unit
  modulo M and \(a_*=a\bmod N_a\) for every a. Thus this single
  rational projects to every required power.

For a reduced rational z let \(H(z)\) be the binary logarithm of
the larger absolute numerator or denominator. A transition from z
to w with \(w=z^2\bmod M\) is exact over the rationals unless
\(2H(z)+H(w)+1>mT\), by clearing the difference. The same statement
at the first address uses T. On an exact transition the height
doubles.

With one fixed h and d over the first 52 states, this forces
\(h>T/3-18\) and \(h+dB_*>mT/3-1\). Otherwise the initial rational
equals 3 by the same size comparison, and 51 exact squarings
exceed either cap. Thus **one fixed-format state exceeds 26.36 TB**,
using \((d+1)h\ge(T/3-18)(mT/3-1)/B_*\). This holds on the fixed
grid even when empty. As a control, exact polynomial interpolation
at 11 smaller addresses recovered all 1,056 projections. At the
common rational argument, ten transitions were ordinary equalities
and the remaining 85 required modular reduction.

## Varying the degree and width on every square

The following bound allows arbitrary h and d at each step. Draw
the [random shortlift grid](grid_sphere_shortlift.md) including its
random slope. Except with probability below \(2^{-70}\), when the
initial common-factor test does not settle the grid, the first r
states require at least **0.583 device-years** of dense writes at
320 GB/s. For the full T-state binary stream the bound is **1.166
device-years** unless the first pixel already gives the shorter
\(3^{2^r}=-1\) certificate. In both cases the savings in writes
compared with individual full-width states are below **6,690×**.
The counts assume one fresh off-chip write per state. They exclude
arithmetic, and do not price sparse representations or algorithms
skipping intermediate states. [Bandwidth](https://www.nvidia.com/en-us/data-center/tesla-t4/)

### A bound that includes composite labels

Fix the first address. By the shortlift density estimate, any odd
divisor q occurs there with probability at most
\(198(1/q+2^{11-r})\). For **any fixed nonzero integer** Z of
\(\log_2|Z|<2^{128}\), the probability \(N_{a_0}\mid Z\) is below
\(2^{-16200000}\).

To see this take \(c=0.89,\ s=0.12\). There are at most
\(2^{128}\) distinct primes dividing Z. A common prime above
\(2^{(1-c)r}\) costs at most \(2^{128+9-(1-c)r}\) probability.
Otherwise, if \(N_{a_0}\mid Z\), multiply its prime factors with
multiplicity until reaching \(2^{cr}\). The resulting divisor q
lies between \(2^{cr}\) and \(2^r\). A union bound over all odd
integers supported on primes dividing Z costs at most
\[
  2^{19-scr}\prod_{p\mid Z}(1-p^{-1+s})^{-1}.
\]
The log base two of the product is at most
\(3\cdot2^{128s}/(s\log 2)\). Indeed \(-\log(1-x)\le3x\) here,
and one can dominate the sum by the corresponding integral over
the first \(2^{128}\) positive integers after one. The two terms
have binary logarithms below \(-18270467\) and \(-16222252\).

At a composite label the [extra-divisor event](grid_sphere_shortlift.md)
excludes outside probability \(2^{-71}\) any prime factor one
modulo \(2^{128}\). If some \(y_j(a_0)=\pm1\), each local order
is a power of two, hence divides \(2^{127}\) even at repeated odd
prime factors. This forces \(N_{a_0}\mid 3^{2^{127}}-1\), covered
by the fixed-integer bound. At a prime the two-part of the order
is \(2^{r+1}\). A sign is impossible before step r and at later
steps requires the stated short certificate. Thus the first
address keeps both rational representations away from \(0,\pm1\)
over the applicable stream.

### Small widths cannot recur at intermediate distances

Call a state small if \(h\le8000000\). At the first address its
possible rational values belong to a fixed list of fewer than
\(2^{8000060}\) choices, by the \(h_P+17,h_Q+17\) bit bounds,
allowing both signs and all splits of the bit budget. If two such
states are g steps apart, \(24\le g\le84\), clear the difference
between the later rational and the earlier one raised to \(2^g\).
Its numerator has log magnitude below
\((8000000+17)(2^{84}+1)+1<2^{128}\) when nonzero. Exact equality
would force height at least \(2^{24}\), since a rational outside
\(0,\pm1\) has height at least one. Apply the fixed-integer bound
to all pairs of list entries and 61 gaps. Their total exception
probability is below \(2^{-100000}\). No choice of starting index
is needed since the same list covers all states.

### Cost of the remaining states

In every block of 145 states there are 61 consecutive states with
\(h>8000000\). Either the first 61 suffice or a small state there
forces the 61 positions 24 through 84 steps later to have large
width.

On those 61 positions let \(H_j=h_j+d_j B_*+1\), controlling the
height at \(a_*\) with at least one bit of slack. Then
\(\sum H_j\ge0.9mT\). If all first ten heights are at least
\(0.1mT\), this follows immediately. Otherwise start at such a
smaller height and follow 51 transitions. All exact would give
final height at least \(2^{51}>mT\). At the first inexact step,
the preceding true heights doubled at each step. Their sum through
that step's input is twice its height minus the starting height.
Adding the next height and the one bit of slack gives the claim by
the cross-product bound.

Each of those states costs at least \(8000000H_j/B_*\) bits.
For S states the resulting total is bounded below by
\[
       \left\lfloor S/145\right\rfloor\,
       \frac{0.9mT\cdot8000000}{B_*}.
\]
The replay verifies the constants with 128-bit interval arithmetic
and integer inequalities. It used one low-priority thread and 0.285
CPU seconds excluding Node. No full-size power was computed.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_liftwindow.py
~~~
