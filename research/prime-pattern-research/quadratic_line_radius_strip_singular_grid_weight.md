# Lowering the price of a dyadic split by projecting the weights

## Protocol · 2026-12-19

Refine the [tower calculation](quadratic_line_radius_strip_singular_grid_tower.md)
using the actual primes in the [oriented
stock](quadratic_line_radius_strip_singular_grid_aligned.md).

* Instead of successively dividing out the leading
  powers of \(E_2\), project the homogeneous terms
  to modular forms by an explicit derivative sum.
  Predict that the extra denominator exponent beyond
  the binomial cost is at most
  \(\lfloor\log_2(2d+3)\rfloor\). Check the formal
  commutator, annihilation of derivatives, normalized
  decomposition, and removal of \(E_2\) on each
  \(U E_2^a E_4^b E_6^c\) with \(a+2b+3c\le9\).
  Verify the 2-adic integrality termwise after
  the normalized derivative multipliers on these
  monomials. Check the interval bound separately.
* At \(l=17\bmod24\) predict preservation of the
  odd part of the exponent modulo eight in every
  nonzero term. Compare full truncated Hecke images
  of powers through 64, through index 160, for
  the first five such primes, then the next five.
  Check all possible exponent chains for the
  proposed bound through \(h=2048\).
* Test a new depth-ten symbolic center at trial
  bound 16,384 with the smaller mandatory stock.
  Retain the same stream and pivot order. Require
  an odd residue at minus one, after checking every
  final symbol and the height permutation. Price
  the full TF25 construction at depths 14 and 15.
  Reject each proposed identity on any discrepancy.
  Only small powers and one low-priority local thread.

Before the replay, charge the \(4^{r+j}\)
factor in the derivative normalization against
the interval denominator. For \(r+j\ge1\) it
saves at least two more bits since
\(2t-v_2(t!)\ge2\) for \(t\ge1\). For a tail of
length below 24 cap the number of odd exponents
in a fixed residue modulo eight at two after
excluding multiples of three.

### Follow-up after the first replay

At depth fifteen the simple 100-bit cap for
every factor exceeds the target. Use \(2^{44}\)
only for the mandatory primes, which need just
the fixed ray and the sign at three. Retain the
100-bit cap for the fresh wheel pool. Test a
relative Chebotarev error below .04 including
mandatory deletions, and verify the size and
height inequalities. At sixteen bits test
whether even the smallest possible oriented
mandatory stock alone exceeds the trace ceiling
by counting its coordinate residue pairs.

## Result

With the same Dirichlet and ray data, degree-1,536
number-field GRH and the [oriented sampling
law](quadratic_line_radius_strip_singular_grid_aligned.md)
modified below, the primitive row after all TF25
trial primes can be made **odd at minus one modulo
32,768**. The probability of deficient span stays
below \(2^{-35100}\). On a smaller wheel through
16,384 the explicit depth-ten example below uses
only proved prime factors and elementary symbol
checks. Its parity is unconditional.

At depth sixteen the **specific sufficient stock**
proved here exceeds the entire current center
ceiling, even before the wheel solve. This is a
cost limitation of this sufficient condition.
The row parity marks composites as well as primes,
and still includes labels below the target size.

### The normalized modular projection

Use \(U=\eta(\tau)^8,\ Q=e^{2\pi i\tau},\ \tau=3z\)
as in the [tower proof](quadratic_line_radius_strip_singular_grid_tower.md).
On the space \(U\mathbb Q[E_2,E_4,E_6]\), put
\(A=12Q\,d/dQ,\ B=\partial/\partial E_2\).
The derivative formulas give
\([B,A]P=kP\) on a homogeneous term of weight
\(k\), including weight four for \(U\).
Use \(x^{\underline r}\) for a falling product
and \(x^{\overline r}\) for a rising product.
Define
\[
 \Pi_k P=\sum_{r\ge0}
 \frac{(-1)^r A^r B^r P}{r!(k-2)^{\underline r}} .
\]
The sum ends at the degree in \(E_2\), at most
\((k-4)/2\). In \(BA^r B^r P\) the commutator
term is \(r(k-r-1)A^{r-1}B^rP\), cancelling the
previous summand after applying \(B\). Thus
\(B\Pi_k=0\). Also \(P-\Pi_kP\) belongs to the
image of \(A\), and \(A\) applied to a nonzero
polynomial increases its degree in \(E_2\) by
one with nonzero leading coefficient. This
proves directness and \(\Pi_k A=0\).

Iterating the direct sum and using
\(B^j A^j Z=j!(k-2j)^{\overline j}Z\) for
\(BZ=0\) of weight \(k-2j\), obtain
\[
 P=\sum_{j\ge0}
   \frac{A^j \Pi_{k-2j}(B^j P)}{j!(k-2j)^{\overline j}} .
\]
Here \(Aq^n=4nq^n\). For \(K=k-2j\) let
\[
 G_j=\frac{4^j\Pi_K(B^jP)}{j!K^{\overline j}},\qquad
 [q^n]P=\sum_j n^j[q^n]G_j .
\]
Each \(G_j\) is modular in the multiplier space
used in the tower proof. We need control of its
coefficient denominators at two. Take \(P\)
with integral polynomial coefficients as obtained
after clearing the binomial denominator.

For a term of index \(r\) in this projection,
\(B^{j+r}P/(j!r!)\) is an integral polynomial.
The \(Q\)-derivatives on its integral \(q\)-series
supply \(4^r\) in addition to \(4^j\). The
remaining divisors run from \(K-r-1\) through
\(K+j-1\), omitting \(K-1\). All are positive
and at most \(k-1\le 2d+3\). For \(t=r+j\)
each \(2^i\le2d+3\) has at most
\(\lfloor t/2^i\rfloor+1\) multiples in these
\(t+1\) consecutive integers. Consequently
the valuation loss is at most
\[
 v_2(t!)+\lfloor\log_2(2d+3)\rfloor-2t .
\]
This saves at least two bits when \(t\ge1\).
The single term with \(t=0\) is integral. Put
\[
  L_d=\max(0,\lfloor\log_2(2d+3)\rfloor-2),\qquad
  M'=1+3d+v_2(d!)+L_d .
\]
All \(2^{L_d}G_j\) are integral at two, and
so are their coordinates in the unitriangular
basis. The Hecke argument works over the
localization of the integers at two since all
odd denominators are units. Applying sufficient
Hecke operators to obtain \(M'\) factors of two
pays for the whole binomial projection. A
prime-researcher independently audited both
the commutator and the denominator argument.

### The actual residue of each mandatory prime

The neutral primes are one modulo 32. Those
equal to two modulo three are \(17\bmod24\).
For odd exponent \(e\), \(U^e\bmod2\) has support
in \(e\bmod24\). Its \(T_l\) image has support in
\(17e\bmod24\) since \(17^2=1\bmod24\).
The [strictly smaller basis powers](quadratic_line_radius_strip_singular_grid_tower.md)
therefore have exponents in \(17e\bmod24\), by
their distinct first terms. For even \(e\) apply
this to the odd part before squaring. The odd
parts now decrease while **keeping the same
residue modulo eight**. Among any 24 consecutive
integers only two of the three in that residue
are prime to three. This proves the new count
at \(d=2^{s-3}-1,\ h=1+\lfloor d/2\rfloor\),
\[
 H'=2\lfloor h/24\rfloor+
        \min(2,\lceil(h\bmod24)/8\rceil),\qquad
             n_s=H'M'.
\]
Each \(n_s\) is sufficient to make both full
rows vanish at every child and leave exactly
the norm correction at that depth.

| \(s\) | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(n_s\) | 28 | 60 | 248 | 756 | 3,048 | 11,220 | 44,968 | 175,956 | 704,168 | 2,800,980 | 11,205,288 |

At fourteen bits the [original box](quadratic_line_radius_strip_singular_grid_aligned.md)
gives at most 276,785,600 bits in \(b\), 368,522,795
expected pair trials rounded up, 4,238,012,133
expected random bytes rounded up and 531,428,352
rotated 64-bit words. At fifteen bits this
uniform bit cap would give 486,466,800 bits.

## Split the supply by task

Use a smaller box only for the required 2,800,980
neutral primes and one special prime. Each of these
needs an orientation and at most the one norm
symbol at three. Thus in the [ray field calculation](quadratic_line_radius_strip_singular_grid_aligned.md)
take \(d_{\rm mask}=3\) and \(x=2^{44}\).
Use signed coordinates in \([-2^{22},2^{22})\)
with the same two prescribed residues, giving
\(2^{34}\) equiprobable pairs per stock. Every
eligible rational prime has exactly one such
pair, with the sign prescribed.

The discriminant log is below 9,247 and the
[explicit Chebotarev bracket](https://arxiv.org/pdf/2301.13457v2#page=24)
below 4,723 using \(30<\log x<31\). The first
deletion estimate charged all \(2^{25}\) small
integers and gave .084102, failing the planned
.04 bound. Only primes with the specified
coordinates need deletion. Below \(Y=2^{25}\)
the absolute coordinates are below 5,793, giving
at most \(364^2\) pairs in the specified residues.
With all earlier mandatory primes removed,
the error relative to \(\operatorname{Li}(x)/768\)
is at most
\[
 \frac{31}{x-2}
 \left(2^{22}\cdot4723+768(364^2+2800981)\right)<.04 .
\]
For the fresh 2,100,000 columns use the original
100-bit box, deleting the longer mandatory list.
The corresponding relative error is still below
.0004, so the [dual span bound](quadratic_line_radius_strip_singular_grid_aligned.md)
is preserved for all the wheel equations.

This gives
\[
 \log_2 b<44(2800981)+100(2063687)=329611864 .
\]
The rational starting height exists. Adding at
most 511 to it realizes \(N=-1\bmod32768\) with
odd parity at \(2X<A_j<2^{5122}X<D^3/4\).
All terms pass TF25, and the [prior supply of
proof-class labels](quadratic_line_radius_strip_singular_grid_ray.md)
above \(X\) still exceeds \(2^{2074984}\).
The full sum at this restricted residue has more
than \(\sqrt{A_j}/16384\) terms by counting the
four square roots and excluding multiples of
three and 31. The specified proof class occupies
less than \(2^{-163731854}\) of it by the previous
count. This gives neither a size cut on the odd
sum nor a bound on its actual prime yield.

### A limit at sixteen bits

Each mandatory neutral prime has a representation
by the given ordered residues modulo 32 and
\(2u^2+uv+4v^2=2\bmod3\). Of nine ordered
residue pairs at three exactly four work.
For \(x\ge2^{25}\) completing the squares bounds
the lengths of the coordinate intervals at
\(1.5\sqrt x\) and \(1.1\sqrt x\). Counting four
classes modulo 96 gives at most
\[
 4x(1.5/96+1/5700)(1.1/96+1/5700)<x/1024
\]
possible pairs. Hence the \(i\)-th such prime
above the wheel exceeds \(1024i\). At
\(n=11205288\) their product exceeds
\(1024^n n!>(1024n/3)^n\), since \(e<3\).
Now \((n/3)^2>2^{43}\), so this costs over
**352,966,572 bits** against the ceiling
\(\log_2(D^3/4)=352532833\). This rules out
the stated sufficient stock with this ceiling.
Different annihilators and larger centers with
a subsequent size restriction are outside it.

### Cost to obtain a row at fifteen bits

Using the same rejection law with relative bounds
.04 and .0004 on the two stocks, the expected
number of coordinate pairs is at most 67,836,247
and 220,588,236 respectively, rounded up. Packed
randomness totals at most 2,825,068,754 expected
bytes before any deficient-pool retry. Direct
accumulation of the mandatory signs takes
5,780,348,076,947 symbols in addition to the
4,333,742,700,000 fresh entries. Alternatively
the mandatory product and its residues must
be computed and verified. The three 4,096-bit
parity rows take 1,536 bytes and up to
1,868,032,512 rotated words. The [panel costs](quadratic_line_radius_strip_singular_grid_ray.md)
still include the 541.73 GB external store,
10.22 GB main arrays and 14.36 ideal traffic
days. At the new upper height the proof and
independent replay on one eligible position
take 84.69–108.65 projected T4-days. With 75
days reserved this leaves 166.99–190.95 days
for all other work including localization,
prime certification of the input stock and
all non-traffic costs. These are unmeasured
rates. No full-wheel allocation was made.

## Finite controls and reproduction

The [formal and numerical replay](quadratic_line_radius_strip_singular_grid_weight.py)
checked 53 monomials, 575 normalized multipliers
and 71,680 omitted-integer cases. The longest
possible reduced chains at \(h=512,1024,2048\)
had lengths 43, 86 and 171. All 430 finite
Hecke inputs passed, with 35 of 215 and 19 of
215 nonzero images in the two groups.

At the wheel through 16,384 and depth ten,
take the [specified stream](quadratic_line_radius_strip_singular_grid_aligned.md)
with 3,048 mandatory neutral factors and the one
special prime. The following 1,901 stock positions
complete the span. The selected 3,993 factors
include 3,516 equal to two modulo three. The
product has 116,622 bits, \(b\bmod10^{12}=404283850801\)
and the first height \(j=33514638\) works.
The odd residues of \(N\bmod1024\) are
\(63,383,575,703,831,895,1023\).

The [independent implementation](quadratic_line_radius_strip_singular_grid_weight_check.py)
used exact trial division after a Fermat screen,
Euler powers, row elimination from the lowest
column, and Jacobi symbols on the product. It
reproduced all 1,897 negative symbols, the
counts, height and seven odd labels. Its separate
rational log series gives
\(8.84710352<\log_2(A_j/X)<9.84710353\).
The passing offsets among sixteen heights are
\(0,2,3,5,7,10,15\). It computed the correction
by cubing in the quadratic ring and grouping
the conjugate ratios in \(C_3\times C_{16}\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_weight.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_weight_check.py
~~~

The first replay used .57 M4 CPU seconds and .60
wall seconds. The failed and corrected smaller
box checks used .24 and .26 CPU, .28 and .30
wall seconds. The independent replay used .70
CPU and .76 wall seconds. Peak RSS 58,720,256
bytes. No full target powers, GPU or cloud.

### Further control on correction cost

A prime-researcher proposed merging the conjugate
ratios at each power-of-two step. Check all depths
six through fifteen against the three unreduced
rows, on prefixes of the oriented stock with one
special prime and the first 17, 158 and 513 neutral
primes, and on the ten-bit center. Test the two
largest terminal carry residues and the grouped
rotation budget on a synthetic full count of
4,864,668 factors. This last test compares counts
only. Reject a single lost parity or rotation
bound violation. Keep the cost of the per-prime
pass separate.

### Carry equal ratios before moving the rows

Only \(C=2^{s-6}\) ratios occur for the oriented
stock. Indeed \(q/t_q^2=1\bmod32\), so modulo
\(2^{s-1}\) write this ratio as \(33^{h_q}\).
The order is \(C\) by successive squaring, also
at \(s=6\) with the trivial group. Start with the
all-plus orientation in class \(1+n\bmod3\)
and odd component \(z\prod t_q\). Switching one
prime increases the class by one modulo three and
adds \(h_q\) to the exponent of 33. In the binary
group algebra \(X^3=Y^C=1\) this requires just
\[
                \prod_{h=0}^{C-1}(1+XY^h)^{m_h}
\]
where \(m_h\) counts the corresponding primes.

At layer \(i\), an odd count contributes one
shift at \((2^i,2^i h)\). Carry its integer
half to layer \(i+1\), merging indices modulo
\(C/2^{i+1}\). This is exact by Frobenius.
At the terminal layer \(i=\log_2 C\) the ratio
shift vanishes. Positive powers of \(1+X^C\)
have period three in the exponent, since the
fourth power equals the first. Reduce a positive
count to one, two or three and use at most two
binary factors. The total number of shifts
is at most \(C+C/2+\cdots+2+2=2C\).
At depth fifteen the three packed parity rows
now require 192 bytes and the shifts write at
most **24,576 rotated 64-bit words** after the
per-factor pass. This counts the rotation output,
excluding the accompanying XORs, source loads,
logs, counts and product accumulation.

The [grouped replay](quadratic_line_radius_strip_singular_grid_ratio.py)
matched all 30 prefix cases, with at most 341
shifts, and matched the independent ten-bit result
using twelve shifts. The synthetic full count
gave 513, agreeing with independent binary
expansion of every bin. Five terminal tests
also passed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_ratio.py
~~~

The grouped run used .44 M4 CPU and .47 wall
seconds, peak RSS 59,473,920 bytes. This improves
only the correction stage. The 50% discovery
comparison stays at 252,934–253,125 T4-years.
