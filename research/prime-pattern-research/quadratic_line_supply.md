# Supply on the short odd-parameter line

## Protocol · 2026-12-18

Use the [line family](quadratic_line_start.md) with
\(k=83048208,\ j=256,\ K=2^k,\ L=2^j,\ X=K/L\).
Fix either sign \(\sigma\). Put \(b=\sigma-mX\)
for all odd \(L/8<m<L/4\). Keep the same odd wheel
through \(B=2^{25}\), then require both primitive
gcd filters. Test whether at least 1% of this finite
interval survives and whether disjoint blocks of \(B\)
consecutive odd inputs supply pairwise coprime real
ideals. Check separately what this implies for
rational norms.

* Recompute the small-prime and root counts with
  segmented arithmetic. Use exact integer rounding
  to enclose the first eleven power sums of forbidden
  fractions and Newton's identities to evaluate the
  order-10 and order-11 Bonferroni bounds. Check
  integer interval errors, including a progression
  cut out by a larger prime in either gcd. Use the
  previous bounds on the large-prime reciprocal sums.
  For dense-block counts, also try a uniform upper
  bound from order four through 256.
* Before applying this to the target, compare both
  signs at \(k=12,14,16,18\), \(j=k-4\), using
  all the declared odd parameters, a wheel through
  31 and blocks of 32. Check first-power and merged
  roots, pointwise divisibility, the dyadic valuation,
  the line difference, all retained pairs within each
  block, and shared rational prime factors. Use direct
  field images at common primes to test for common
  ideals. Compare the rounded symmetric sums with
  exact small products and the Bonferroni interval
  counts with exhaustive counts. Include artificial
  short progressions cut by primes above 31.
* Price direct sampling and a segmented implementation,
  including all rejected inputs. Keep the existing
  local-density scenario separate from the finite
  supply guarantee. Use a single low-priority core,
  no target-size powers and no new ranking holdouts.

### Second test after the first census

The lower bound at \(B\) gives about 4.15 million
survivors per block in the mean. Double the block
width to \(2B\) and screen all additional primes
through \(2B\) in the two fully split classes.
Use a union bound on this extra layer inside the
wheel survivor set and repeat the upper-cap argument.
Predict a mean above seven million and a positive
fraction of blocks with at least 5,171,096 survivors.
On the same toy inputs double the block width to 64
and compare direct screening through 63 against
screening the fully split classes after both gcds.
Check all pairs again. Evaluate the conditional
change in the local-density model at the deeper
cutoff, including any exceptional primes in the
additional layer.

For timing only, run both reduced gcds on 4,096
raw draws using Python's random seed 20261218
and alternating signs. Check the power-sum
intervals separately on the exact wheel prefix
through 256.

## A finite supply with cheap gcds

There are \(M=2^{252}\) odd parameters for each
sign. Taking \(U=L+m,\ P=2L^2-U^2,\ Q=2(L+\sigma U)\)
gives
\[
 c=\sigma-UX,\qquad d=X(PX+Q),\qquad
 A=2L^2X^2-1,\quad D=2(LX+1)^2-1 .
\]
In this interval \(d>0\) increases strictly with
\(b\). Hence the norms \(N=A^2-2d^2\) are distinct
and \(2K^4<N<4K^4\). Here \(v_2(d)=k-j+1\)
since \(v_2(Q)=1\). The [sparse power proof](quadratic_line_power.md)
uses \(v_2(N-1)=2(k-j)+3\).

The primitive filters need only small moduli. Set
\[
 R_A=|P^2-2L^2Q^2|,\qquad
 R_D=|2(L\sigma+U)^2-U^2|.
\]
Both are nonzero by irrationality of \(\sqrt2\)
and have at most \(4j+6=1030\) and \(2j+4=516\)
bits respectively, using \(U<5L/4,\ |Q|<9L/2\).
Modulo \(\gcd(A,d)\), \(X\) is a unit, \(PX=-Q\)
and \(2L^2X^2=1\), so this gcd divides \(R_A\).
Modulo \(c\), \(U^2D=2(L\sigma+U)^2-U^2\)
and \(U\) is a unit. Thus the exact filters are
\[
 \gcd(A,d)=\gcd(R_A,2L^2X^2-1,PX+Q),\qquad
 \gcd(D,c)=\gcd(R_D,\sigma-UX).
\]
Each needs only \(2^{k-j}\) reduced modulo the
corresponding short integer. These two tests
cost 0.252 CPU seconds over 4,096 raw inputs,
61.54 microseconds per pair on the M4. The
toy replay compared both with direct gcds.

## A certified lower fraction

Index the raw progression by \(m=L/8+1+2i\).
At every odd prime the map from \(i\) to \(c\)
is bijective. Use the [quartic root counts](quadratic_line_start.md)
and write \(\nu_p\) for the number of forbidden
residues. Through \(B\), none of 2,063,688 odd
primes divides \(A\). The only divisors of \(D\)
are 7 and 7,207, each with one root. There are
515,859 primes \(p=\pm1\bmod16\) with four roots
apiece. This gives \(a=515861\) active primes and
\(C=2063438\) classes. Every gcd failure at these
primes is already a wheel failure.

Let \(w_p=\nu_p/p\le1/4\). Starting at \(z_{p,0}=2^{50}\),
take \(z_{p,i}=\lfloor z_{p,i-1}\nu_p/p\rfloor\).
The error against \(2^{50}w_p^i\) is below \(4/3\)
by geometric summation. Enclose each power sum
by \([\sum z_{p,i},\sum z_{p,i}+2a]/2^{50}\).
All vector products fit signed 64-bit integers
since they are at most \(4\cdot2^{50}\).
The sums fit by the harmonic bound
\(4(1+25)2^{50}<2^{63}\). For the extra octave
below the same check works with 26.
Use exact interval arithmetic in
\[
 e_0=1,\qquad je_j=\sum_{i=1}^j(-1)^{i-1}
 e_{j-i}\sum_p w_p^i
\]
and intersect with \(e_j\ge0\).
Take a lower endpoint \(\ell\) of the alternating
sum through order 11 and an upper endpoint \(u\)
through order 10. The replay gives
\(\ell>0.13157415318,\ u<0.13158648962\).

For any \(T\) consecutive indices, or any
\(T\)-term progression with step coprime to the
wheel, the number passing lies in
\[
 [\ell T-E_{11},\ uT+E_{10}],\qquad
 E_j=\sum_{i=0}^j {C\choose i}.
\]
Indeed each compatible set of forbidden residues
has one CRT solution class and incurs less than
one endpoint error. Distinct residues of one
prime are incompatible. Bonferroni therefore
applies with \(E_{11}<2^{206}, E_{10}<2^{188}\).
This argument does not require the raw interval
to span a whole wheel period.

Above \(B\) use the [order bound](quadratic_dyadic_choice.md)
\(a_*=0.00003714\) on the reciprocal sum for \(A\).
All prime factors of \(D\) split for two, so the
[secant sum](quadratic_fold_sieve.md) and its bit
length give a bound
\[
 d_*=0.058664890+(6643856-6283258)/2^{28}.
\]
A factor of \(A\) affects at most two classes
and one of \(D\) at most one. By the
[factor count](quadratic_choice_minor.md) there
are at most \(F=2\cdot3610184+6643856<2^{24}\)
such classes. Each contributes at most
\(u(M/p+1)+E_{10}\) wheel survivors by the
progression bound. Thus the accepted fraction is
at least
\[
 s=\ell-E_{11}/M-u(2a_*+d_*)-
       F(1+E_{10})/M>0.12366810 .
\]
The full gcd loss bound is below 0.007906046.

## Larger blocks and distinct ideals

For a width \(W\) of either \(B\) or \(2B\), partition
all \(M\) positions into equal disjoint blocks.
An upper cap \(c_W\) on survival in **any** block
comes from the order-four upper sum for the
13 active primes through 256 plus
\(\sum_{i=0}^4{49\choose i}/W\). With mean
fraction at least \(s_W\), the fraction of blocks
at or above a threshold \(t<c_W\) is at least
\((s_W-t)/(c_W-t)\). This follows by bounding the
two groups above by \(t\) and \(c_W\).

For \(W=2B\), keep both gcds and additionally
sieve the fully split primes in \((B,2B]\).
All prime divisors after the gcds are fully split.
The added octave has 1,894,120 primes, of which
473,570 are fully split. None of the latter
divides \(AD\) by direct modular powers. Put
\(a'=473570\). Summing \(4/p\) over these
primes by integer flooring and allowing one
rounding unit per prime gives an upper bound
\(v<0.03921531603\). The progression argument
therefore gives
\[
 s_{2B}=s-uv-4a'(1+E_{10})/M>0.11850790.
\]

| Width and sieve limit | Mean survivors above | Cap below | Required survivors | Fraction meeting requirement, at least |
|---|---:|---:|---:|---:|
| \(2^{25}\) | 4,149,613 | 0.41188621 | 335,545 | 28.2836% |
| \(2^{26}\) | 7,952,930 | 0.40843621 | 5,171,096 | 12.50904% |

The first threshold is 1% rounded up. The
second uses the previous conservative independent
median. Each sign has over \(2^{248}\) accepted
parameters even at the deeper cutoff, including
over \(2^{223}\) disjoint blocks meeting the second
threshold. The mean counts use the unrounded bounds.

For \(t=\sqrt2,\ \theta^2=2+t\), the principal
ideal from the [real representation](quadratic_line_start.md)
has generator
\[
 \alpha_m=2K+1+tb+\big(b+(t-1)(K+1)\big)\theta
\]
of absolute norm \(N\). For two parameters in one
block of a single sign the difference equals
\(-X(m-m')(t+\theta)\). The relative norm of
\(t+\theta\) over \(\mathbb Q(t)\) is \(-t\),
with rational norm \(-2\). A common prime ideal
would lie above an odd \(p\mid(m-m')/2\), hence
\(p<W\). Screening through \(W\) excludes this.
Thus all survivor ideals within the block are
pairwise coprime. Two rational norms can still
share a prime at different images of \(t,\theta\).

## Sampling, costs and validation

For uniform accepted parameters draw 252 random
bits for the index and reject failed or repeated
draws. The expected number of proposals per draw
is below 8.087 at \(B\) and 8.439 at \(2B\), even
after setting aside 5,171,096 previous indices.
The latter count divided by \(M\) is below
\(2^{-229}\), inside the rounding margin on both
densities. At 2,048 attempts per draw the union
bound on exhaustion across this many draws is
below \(2^{-350}\). Direct comparison against all
989,431 active primes would cost up to about
\(4.32\cdot10^{13}\) expected small-modulus checks
at the deeper cutoff before short circuiting.

For a block instead, initialize the roots once
from \(t^2=2,\ \rho=2\pm t,\ c=\pm(\rho K+1)/\sqrt\rho\)
at the fully split primes. This costs three
modular square roots per such prime and powers,
inverses and affine translations to the raw index.
Use \(c=0\) at 7 and 7,207. At \(2B\) setup needs
2,968,287 modular square roots on at most 26-bit
primes. Four bytes per prime and per root offset
take 19,788,596 bytes plus indexing and scratch.
Use one 8 MiB bitmap. Counting each marked
position per root including repeated marks gives
at most \(W\sum\nu_p/p+\sum\nu_p\) strikes,
68,015,352 at \(B\) or 138,493,241 at \(2B\)
after rounding up. Advance offsets between
segments or translate them for each random block.
The upper cap at \(2B\) allows at most 27,409,690
gcd pairs per block, about 28 minutes if the pilot
rate transfers.

Uniform independent block draws at the deeper
cutoff need fewer than eight scans on average to
meet the stated threshold. A cap of 256 scans
has failure probability below \((7/8)^{256}<2^{-49}\).
Selecting uniformly among survivors of a random
dense block changes the sample law. The density
model below assumes the rate transfers to this
selection too.

Use the [local line model](quadratic_line_start.md)
with its unrounded log margins. At \(2B\) the extra
conditional multiplier is
\(\prod_{B<p\le2B,\ p=\pm1\bmod16}(1-4/p)^{-1}\).
The same integer sum and \(x\le-\log(1-x)\le
x/(1-4/B)\) for \(x=4/p\) put its log between
0.03921531560 and 0.03921532070. This roughly 4%
gain comes entirely from ordinary sieving. The
finite estimates prove supply. Prime frequencies
and correlations on the sparse progression remain
unmeasured.

| Limit | Local rate per survivor | Independent tests for 50% | Projected T4-years |
|---|---:|---:|---:|
| \(B\) | \(1.34043\)–\(1.46688\) times \(10^{-7}\) | 4,725,323–5,171,096 | 332,994–364,408 |
| \(2B\) | \(1.39404\)–\(1.52554\) times \(10^{-7}\) | 4,543,604–4,972,235 | 320,189–350,394 |

Use the [signed proof price](quadratic_line_power.md)
of 25.721604 days per path, including the successful
test in the trial count and adding an independent
proof replay. Charge 75 days for setup, recovery,
retries and other overhead, plus 1 ms per raw slot
on \(2^{26}\) slots at \(B\). At \(2B\) charge
all expected scans, below 6.214 days of slot costs.
This reserve must cover the wheel setup, discarded
slots and gcds. The full sieve, device rates and
actual retry requirements remain unbenchmarked.
There is no training or inference. The ordinary
sieve gain falls far short of tenfold. Selection
or shared computation would have to supply most
of the remaining improvement.

Run the [one-core replay](quadratic_line_supply.py).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_supply.py
~~~

The 2,720 toy positions gave 1,549 wheel survivors,
1,539 passing the gcds and 1,406 passing the
extended screen. Both accepted sets contained all
222 primes in the raw interval. The replay checked
16 merged roots, 632 progression counts and all
13,250 retained pairs within the narrow blocks.
Of these 188 shared rational factors. In the wider
blocks 159 of 22,542 pairs shared rational factors.
All 190 and 160 common prime occurrences respectively
gave distinct residue images of \(t,\theta\).
The exact prefix product through 256 was
0.40436018968655, inside the interval from the
rounded power sums. These are mathematical controls
on the same toy ranges. The [independent wheel](quadratic_line_window.md)
recomputed the active primes, exceptional roots
and density bounds and added a sliding-window
certificate using the same large-prime estimates.

The final low-priority M4 run including both
octaves and the gcd timing used 0.85 CPU seconds,
0.89 wall seconds and 63,340,544 bytes peak
resident memory. Pilots were additional. All
target arithmetic used small moduli. No GPU,
Colab or new prediction holdout was used.
