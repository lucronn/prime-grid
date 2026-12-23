# Can the actual base-three chain use a midpoint sign?

## Protocol · December 21, 2026

The [moving-shift study](gfn_cm_moving.md) conditions on
opposite neighbor signs. In the [production proof](gfn_order_remainders.md)
the actual input is three. With \(N=B^E+1=M^2+1,\ M=B^{E/2}\),
\(4\mid M,\ 3\nmid B\), every N is 17 modulo 24. Thus
the Jacobi symbol of three is −1 and those of its neighbors
two and four are **both positive**, even on composite inputs.
The same holds after negation. Both signs at the neighbors
of either inverse are negative. The random-branch bounds
do not by themselves determine the behavior at this seed.

* Before the first calculation, fix the 24 signs of
  \(3^M+\sigma u3^j\) with \(\sigma=\pm1,\ u=1,M\)
  and \(0\le j\le5\). Include the constant and the bit
  \(B\equiv1\bmod3\). For \(B=2^s d,\ s=1,4\), take
  all odd d coprime to three in [5,1200) at \(E=4,8,16\).
  Confirm on fresh d in [1201,3600) at \(E=32,64\).
  The parent received this protocol before the initial
  census. Use every certified prime, leaving zeros
  inconclusive. Reject a universal affine parity rule on
  a panel if its binary matrix has full column rank.
  The pilot gave full rank separately in each split and
  shift. Reproduce the prime counts, both ranks and both
  signs at the actual seed. Check the signs by Euler
  powers on each panel's first prime and the rank by
  independent column elimination. These are falsification
  tests on primes, with no classifier or composite labels.
* For the [list power](gfn_grid_trial.md) put
  \(P=M^2/(2W)\), \(W\mid M/2\) odd. Price two ways to
  recover \(z=3^M\bmod N\) for an optional sign test.
  Compare direct powering of z on surviving inputs to a
  side calculation using prefixes of the original power.
  Test the natural late checkpoint as well. Check all
  three against direct modular powers for W=1 and the
  full odd radical of d, on the first three d and the
  first proved prime of each panel. Try window widths
  three through eight and parity-damaged corrections.
  Include ordinary integer and composite-ring equality
  checks. Keep the original proof endpoint and side tests.
  Use the two physical inputs of the mixed trial to
  determine prefix lengths, memory and break-even screen
  requirements. Require a proved screen and protected
  joint implementation before granting a saving.

## What fails on the fixed seed

The [replay](gfn_cm_base_three.py) gives full binary rank
**26 of 26** in each of the four panels. There is no
nonidentity product of these 24 signs whose value is
determined by B modulo three throughout any one panel.
This even permits choosing a separate product for each
panel. A restriction only at much larger exponents, a
nonlinear test or extra conditions on the base require
other evidence.

| Shift | E | Bases per E | Certified primes by E | Pooled rank |
| ---: | --- | ---: | --- | ---: |
| 1 | 4, 8, 16 | 399 | 78, 28, 28 | 26 |
| 4 | 4, 8, 16 | 399 | 60, 16, 16 | 26 |
| 1 | 32, 64 | 800 | 19, 17 | 26 |
| 4 | 32, 64 | 800 | 17, 14 | 26 |

The preliminary GMP primality filter only selects rows
to prove. For each prime q dividing B, seek \(2\le a\le32\)
with \(a^{N-1}=1\bmod N\) and
\(\gcd(a^{(N-1)/q}-1,N)=1\). At every prime divisor
of N the order of a must then carry the full q-part
of \(N-1\). The product of these q-parts is \(N-1\),
forcing that divisor to be N. All 293 selected rows
passed this certificate and none had a zero sign.
Independent Euler powers matched the first prime in
each of ten cells. Column deletion and row elimination
gave identical ranks.

Encode a negative sign as one. Use u, j, sign as the
loops from outermost to innermost, with \(u=1,M\)
and minus preceding plus. The first sign is the low
bit, bit 24 is one and bit 25 is the mod-three bit.
In table order then ascending E and d, the SHA-256
of ASCII decimal shift, E, d and row separated by
single spaces and terminated per row by LF is
`2c8f1491718bea8584a47c9dc4995067dc4228180b5bf405ad9b8e350e2218b9`.

## Two exact midpoint schedules

Use \(t=v_2(M)\) and \(R=M/(2W)\), so that \(P=MR\).
The physical W divides the odd part of M. Its retained
prime powers have exponents at most 16, whereas each
base prime occurs to exponent at least \(2^{22}\)
in M. Both schedules return exactly \(H=3^P\bmod N\)
on continuation. A separate sign probe must be verified
and justified before it can eliminate an input.

### Split power

First compute z by the original mixed and plain
squarings driven by the bits of M. On surviving inputs
raise z to R. Precompute \(z,z^3,\ldots,z^{2^w-1}\)
using one square and \(2^{w-1}-1\) unequal products.
Read R left to right, taking a longest odd window of
up to w bits at each one. Start by loading the leading
window. The remaining nonzero windows begin at least
w bits apart since each ends at the last one among
the next w positions. With \(l_R\) the bit length of
R, the complete table and powering use at most \(l_R\)
squares and
\[
 2^{w-1}-1+\left\lceil(l_R-t+1)/w\right\rceil
\]
products, since R ends in \(t-1\) zero bits. The
[fixed-base replay](gfn_window_replay.md) can compress
its powers of three. Here z is an arbitrary large
residue and each table entry uses a full row.

### Reconstruct z from the running prefix

For a different time and memory tradeoff, retain the
binary powering schedule of P even after the probe.
Write \(h=\lfloor\log_2 R\rfloor\),
\(A=\lfloor P/2^h\rfloor\), so \(M\le A<2M\).
For \(m=\lceil\operatorname{bitlen}(A)/w\rceil\)
take the first m fractional digits of M/A in radix
\(2^w\), and let \(c=\lfloor M/A\rfloor\). Equivalently
take the integer quotient of \(M2^{mw}\) by A.
For each nonzero digit \(d_j=2^{u_j}v_j\) with odd
\(v_j\), set \(r_j=jw-u_j\). Then
\[
 M=cA+\sum_{j:d_j\ne0}v_j\lfloor A/2^{r_j}\rfloor+\Delta,
 \qquad 0\le\Delta<1+m2^w .
\]
The truncation loss is below \(A/2^{mw}<1\).
Each additional floor loses less than \(v_j\) in
the sum. The positions \(r_j\in[(j-1)w+1,jw]\)
are all distinct.

While advancing to A the usual binary chain visits
every \(3^{\lfloor A/2^{r_j}\rfloor}\) with nonzero
prefix. Multiply it into bucket \(v_j\) once and
subtract the corresponding weighted prefix from M
modulo \(2^{64}\). The running exponent prefix needs
only its low 64 bits. Skip zero prefixes, and insert
\(3^A\) in bucket one if \(c=1\). In this case all
fractional digits are zero. The displayed bound makes
the final low word equal to the exact correction.
Widths through seven fit even 32 bits for the two
physical inputs. At width eight the larger upper
bound is 5,328,473,600, so 32 bits need more justification.

For buckets \(C_i\) with weight \(2i+1\), \(0\le i<K=2^{w-1}\),
multiply in descending order and use
\[
 z=3^\Delta\left(\prod_{i=0}^{K-1} C_i\right)
 \left(\prod_{j=1}^{K-1}\prod_{i=j}^{K-1} C_i\right)^2 .
\]
Each suffix is the current running product, so the
collapse and correction require at most \(2K+1\)
products, one square and a short power of three.
The original state at A then continues on the last
h bits of P. These equalities use ordinary modular
arithmetic and hold on composite inputs.

### Natural checkpoint near the end

With t squarings left, P has prefix
\((M/2)\cdot(M/(2^tW))\), where the second factor
is odd. This is exactly half an odd multiple of M.
With \(t-1\) steps left the prefix is a multiple of M.
For either remaining length r, raising the state
to W gives \(3^{(N-1)/2^{r+1}}\). At a prime this
has exact order \(2^{r+1}\) by the initial nonsquare
sign. Testing that order directly consumes the
remaining squarings.

The [rotated binomial bound](gfn_rotated_signs.md)
already covers the abstract dyadic root model. It
permits only 24 additional steps of uniform saving
beyond the 23 available from the
[known orientation](gfn_rational_axis.md). The
order observation does not supply a new sign test.

## Price sensitivities

The [list trial](gfn_grid_trial.md) gives the two actual
inputs. Enclosing repeated squaring by 192-bit integer
mantissas with outward rounding gives the following
bit lengths. The calculation never runs a physical
modular power.

| Shift | Odd d | M | P | R | A | W |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 55,826,137,939 | 166,514,799 | 333,029,400 | 166,514,601 | 166,514,800 | 198 |
| 1 | 425,666,959,249 | 166,224,186 | 332,448,130 | 166,223,944 | 166,224,187 | 242 |

Use 6.4009265 and 6.1468673 ms for the original
mixed and plain steps and 7.853344 ms per export from
the list trial's upper prices. For a wide square and
unequal product transfer the [archived trial](gfn_product.md)
rates of 6.885231 and 11.020750 ms. The direct split
pays one export and the prefix method one export per
sampled state. Charge the latter for m samples, even
at zero digits, and 65 wide squarings for the small
correction and final square. A stress variant of the
split uses 12.741798 ms per product including a
conversion and comparison, and adds 10% to the
continuation, as in the ordinary replay.

At **width seven** the table alone occupies 6,144 MiB,
with 96 MiB per six-field row. Widths six and eight
would use 3,072 and 12,288 MiB respectively, before
workspace, transfers or recovery data. The two
baseline arithmetic totals are 2,123,171.89 and
2,125,844.84 T4 seconds. For cost \(C+uD\), u the
fraction continued, the break-even value is
\((\text{baseline}-C)/D\). Here the balanced case
assumes a free, perfectly safe probe with \(u=1/2\).

| Shift | Method | C seconds | D seconds | Break-even u | Balanced saving | Speed ratio |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 4 | Split | 1,061,587 | 1,382,238 | .768019 | 17.4487% | 1.21137× |
| 4 | Split stress | 1,061,587 | 1,560,958 | .680086 | 13.2399% | 1.15260× |
| 4 | Prefix | 1,514,825 | 1,057,323 | .575366 | 3.7532% | 1.03900× |
| 1 | Split | 1,062,923 | 1,399,589 | .759453 | 17.0815% | 1.20600× |
| 1 | Split stress | 1,062,923 | 1,583,369 | .671304 | 12.7590% | 1.14625× |
| 1 | Prefix | 1,512,181 | 1,061,856 | .577916 | 3.8919% | 1.04050× |

Even a hypothetical balanced probe on the natural
late checkpoint would save just 2.4284% and .6062%
respectively, charging its export and W-th power.
The arithmetic sensitivities omit new intermediate
protection, restart storage, exponent preparation,
sign costs and extra movement. A sign failure on a
prime would further lower the achievable benefit.
No complete schedule here passed an end-to-end gate.
The starting projection was 117,183.784 T4-years.
The separate [whole-grid calculation](gfn_progression.md#matched-prices)
projects 112,281.722 T4-years for 50% including screening,
proof, independent replay, recovery and audits. This
midpoint experiment adds 0% credited saving. The
[matched transfer](gfn_cm_yield.md) tests actual yield.

## Reproduction

The [driver](gfn_cm_base_three.py) checked 38
prime and unclassified fixtures at two choices of W
and a separate \(M=16,\ W=1\) control with \(A=M\).
All 462 schedule pairs agreed with direct powers
and all 462 flipped correction bits failed. Both
late checkpoints agreed for each of the 77 choices.
The next candidate screen must give a necessary
condition beyond the tested affine signs, preferably
at a state that the existing binary chain already visits.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cm_base_three.py
~~~

Final M4 run 1.58 CPU / 1.65 wall seconds, peak RSS
70,828,032 bytes. The first complete replay used
1.63 CPU seconds and the initial sign census .31,
for 3.52 CPU seconds total and peak RSS 71,188,480
bytes. No GPU, cloud work or target prime verdict.
