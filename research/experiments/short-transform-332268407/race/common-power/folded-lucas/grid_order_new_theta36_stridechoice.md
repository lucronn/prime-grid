# Skipping norm coordinates with a structured stride

For the [two-line circle calculation](grid_order_new_theta36_circle.md),
the step already forces a local constraint on each coordinate at 216,697
known primes. Putting 9,303 additional random primes into the stride gives
226,000 such constraints, retaining a **52.8073%** lower probability of
success if the exact extraction and final proof complete. The two sweeps
then generate between \(2^{165870402}\) and \(2^{165870422}\) coordinates.
The reduction in visits still leaves an exponential calculation.
[Bounds and reduced implementation](grid_order_new_theta36_stridechoice.py)

## A small test

Use \(W=6,\ X=2^{30},\ q=5\cdot7\cdot11\cdot13=5005,\ K=8939\).
Take starts 8,939 and 8,940 and a shared stride \(B=22338\) divisible
by 17. Each line has 16 positions. Direct enumeration of positive
solutions of \(x^2+12y^2=n_i\) at every label gave weighted field words
0x248 and 0xae40. All three sweeps returned those words. The table
gives a three-run median for the Python implementation on one CPU thread,
including residue generation, sorting and sparse table construction.

| Restrictions | Coordinates, both lines | Peak table keys | CPU ms |
|---|---:|---:|---:|
| Basic parity and coprimality to six | 194,202 | 29,049 | 42.886 |
| Also use q | 26,394 | 2,568 | 7.210 |
| Also use q and 17 | 14,740 | 1,517 | 7.147 |

The extra stride prime reduced the visits by 44.2%. The timing order
of the two filtered versions reversed across runs, with both near 7 ms.

## Sampling the stride

Use the [certified draws](grid_radial_seed.md) for 226,000 independent
512-bit primes and abort on any duplicate. Keep the original 216,697 in
q. Call the product of the remaining 9,303 primes R. Retain the two
independent uniform starts \(A_j\in[K,2K)\) and the circle labels
\[
 X=2^{332192810},\quad W=9699690,\quad S=4Wq,\quad
 K=\lceil X/S\rceil,\qquad n_{j,i}=1+S/2+S(A_j+iB)
\]
for \(0\le i<L=22500000\). Choose B uniformly among the **multiples of
R** in \([2K,3K)\). Abort if either starting label shares a prime with
R. This costs at most \(2\cdot9303(2^{-511}+1/K)<2^{-495}\).
The final order proof uses only q. The two coefficient addresses, field
arithmetic and decoder are those in the circle calculation.

## Generating only eligible coordinates

Put \(Q=qR\). On each line, c equal to the starting label modulo Q is
constant and coprime to Q. At every prime \(p\mid Q\) keep the x for
which \((c-x^2)/12\) is a square including zero, and keep the y for
which \(c-12y^2\) is a square including zero. Combine the two coordinate
lists **separately** by the Chinese remainder theorem, adjoining x
coprime to six and y odd. Generate their translates through the
respective square-root limits, sort, and feed the lists to the circle
reader with a sparse table. Every exact pair appears. The reader still
checks the remaining congruence and size limit. When skipping x, finish
the Horner shifts down to quotient zero even if no final x lies there.

The conic has \(p-\chi_p(-12)\) solutions modulo p. Each admissible x
has two partners except those with y zero, of which there are at most
two. The same argument applies to admissible y. Each local list thus
has size in \([(p-1)/2,(p+3)/2]\). Their product for either axis is
\[
        Q\,2^{-226000}(1\pm2^{-490}),
\]
using \(3\cdot226000/(2^{511}-1)<2^{-491}\). Since
\(Q<2^{115712000}\), complete periods up to the square-root limits
have rounding loss below \(2^{-1000}\) relative to the main counts.
The unfiltered counts are within two of \(H_x/3,H_y/2\), where
\(H_x=\sqrt{n_{j,L-1}}\) and \(H_y=H_x/\sqrt{12}\). Using
\(\sqrt X<H_x<2^{166096419}\) gives the stated visit bounds.
The same argument using only q saves a factor near \(2^{216697}\)
on the original sampler. The stride adds a factor near \(2^{9303}\)
in coordinate counts. These factors exclude setup time, ordering,
memory access and the extra certified draws.

## Probability check

The [circle moments](grid_order_new_theta36_circle.md#the-moment-bound-with-a-common-stride)
at a fixed B for single primes and composite marks still apply before
the abort. Only the pair bound needs a larger modulus. Partition the
consecutive multiplier values \(B/R\) into \(2^{44}\) balanced bins.
Each bin size t satisfies
\[
  t\ge K/(R2^{45}),\qquad L R(t-1)\le L(K+R)/2^{44}<K/2^{18}.
\]
Thus the same rectangle argument at \(k=A+iB\) applies. For a gap g
the second prime varies in a reduced class of step \(4WgQ\), since
the first prime is larger than the prime divisors of this step. Its
interval has length at least \(X/2^{45}\).

For Q repeat the [conductor estimate](grid_radial_smooth.md#adding-q-without-paying-for-every-character-of-w-separately)
over all small parts \(e<2^{60}\), as in the
[affine estimate](grid_affine_depth.md#prime-count-on-one-attempt).
The replay checks the single-chain point mass times 226,000 is below
\(2^{-0.85\cdot512}\) and duplicate probability below \(2^{-419}\).
Hence a divisor in \([D,2D)\) is included with probability at most
\(D^{-0.85}\). Set \(H=2^{N+44},\ J=De'\) with \(e'\le2^{61}\)
covering both dyadic conductor scales. The four terms
\[
 D^{-0.85}(J^3H^{-0.78}+1+J H^{-0.055}+J^2H^{-1/2})
\]
are bounded at \(D=2^{115712000}\) for the three positive powers and
at \(D=2^{511}\) for the constant. The scale stays below \(X^{0.35}\).
Including the \(2^{180}\) coefficient, fewer than \(2^{27+6+1}\)
boxes and the imprimitive correction gives expected discrepancy below
\(2^{-220}\). Charge \(2^{-60}\) for exceeding \(2^{-160}\).

For exceptional gaps Brun–Titchmarsh now costs at most
\(2N(1+2^{-491})/(221243920-512\cdot9303-45)<3.07\)
times the gap totient ratio. Hence the ordered-pair multiplier is below
\[
 (1+2^{-18})(1+2^{-58})^2
 \left(1.01064+\frac{2.07\cdot1.234}{668}\right)<1.014468.
\]
Substitute this multiplier into the circle's two-start inequality.
Charge the same per-label composite bound and \(2^{-50}\) for all
global losses, including the new abort. The resulting success lower
bound exceeds 0.52807310.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_stridechoice.py
~~~
