# Can we read the count directly from the input product?

The 24-bit count is in the **gcd** D. Taking the same window of
the input product instead always returns the selected size, after
the same normalization. I tested whether a wider window could recover
the count by a different decoding rule. Two 4-position inputs with
identical low **1,246 bits** gave counts zero and one in a direct
reduced experiment. At full size there are two obstructions below.
[Checks and proofs](grid_axis_window.py) · [Exact gcd formula](grid_axis_packed.md)

The results concern a decoder receiving the selected size, the low
bits of the product and arbitrary fixed data independent of the
selection, even the exact common Euler power. A method using the
actual index list or additional information about the selected
product has more inputs.

## New screening records

I extended the two [divisibility scans](grid_axis_strips.py) through
151,171,000. The 512 additional split primes produced 43 records for
43 distinct new positions. Across the original and new intervals there
are **514 exclusions and 8,388,094 unresolved labels**. The scans
matched on every pair. They used 4,506 eligible primes, corresponding
to 37,799,067,648 candidate and divisor pairs. The sorted pairs packed
as little-endian unsigned 32-bit integers have SHA-256
809eb69fbf23f25d28f86b24d4e2baa34d73d17ad6cfb792518e8c674ec98e7d.
[All divisors and zero-based indices](grid_axis_strips.tsv)

## Input products with matching low bits

Write \(k=114371854,\ Q=2^k,\ L_j=QF^2t_j^2,\ n_j=1+L_j\) and
\(P_I=\prod_{j\in I} n_j\). All constants and the 23 choices are
as in the [construction](grid_axis_packed.md#grid-on-a-single-axis).
For \(w\le k\) the window of w bits at bit k is
\[
             (P_I-1)/Q=F^2\sum_{j\in I} t_j^2 \pmod{2^w}.
\]
For the reduced control use the same 144-bit position congruences
and off multiplier, depth three, \(F=1,\ k=1096\). The eight labels
have 2,146 to 2,154 bits and all are below \(Q^2\). Only position
seven passed the individual base-three Proth test. The two subsets
\(\{0,3,5,6\}\) and \(\{1,2,4,7\}\) gave the same 150 bits at k,
equal to hexadecimal 3400000000007e00000000001c000000000004.
The next bit differed. Computing the shared gcd on each subset
returned one and the prime label at seven respectively.

### Parity for arbitrary selections

On the 8,388,137 positions surviving the original cutoff of 151,151,000,
suppose that any one is prime. **No rule based on the low \(k+145\)
input bits can give even the prime parity for every subset of that
pool.** The new 43 witnesses are used here as known answers inside
the original pool.

Indeed \(t_j^2\equiv t_0^2(1+2^{48})^{2j}\bmod 2^{145}\) since
squaring the original odd congruence gains a bit. This is a
quadratic in j modulo \(2^{145}\), expanding in powers of
\((1+2^{48})^2-1\), a multiple of \(2^{49}\). Thus two equally
sized subsets with the same sum and sum of squares have identical
input windows.

On any 13-term arithmetic progression of surviving indices split
the eight subset sums of the steps (1,2,4) by parity of subset size.
Do the same with (1,3,5). Apply these patterns at each translation
fitting the 13 positions. The two sides agree through quadratic
moments by third differencing. A correct parity rule forces the sum
of the eight corresponding prime bits to vanish modulo two on each
translation. The replay enumerated all 8,192 binary words of length
13. Just eight obey all ten equations, and each repeats with period
four.

This forces the same prime bit at all survivors in each class modulo
four. To see this, let a,b be consecutive survivors of that class.
Their gap is at most \(4(471+1)\). Choose the common direction
toward the longer end of the grid. For either orientation, use steps
of magnitudes d and \(d+(a-b)/4\) in the forward case, or d and
\(d+(b-a)/4\) in the reverse case. The fourth steps coincide. Use
\(473\le d\le473+24\cdot471\). Even the longer step fits for all
12 steps, since the available distance is at least
\(2^{22}-1-4\cdot472\). Each of the 471 missing indices forbids at
most 24 choices of d. Hence some pair of progressions works.
The new exclusions include every residue class modulo four, so all
the bits would be zero, contradicting the assumed prime.

### Presence on the latest pool

After all 514 exclusions, suppose the prime count r satisfies
\(1\le r\le148897\). Even deciding whether an arbitrary subset has
a prime is impossible with the same window. Start at a prime index
and form an eight-term progression toward the longer boundary.
There are at least 599,186 possible positive step magnitudes. At
most \(7\cdot514\) hit an exclusion. The four positions on the side
opposite the initial point in the (1,2,4) pattern disallow at most
\(4(r-1)\) more magnitudes if they must avoid other primes. There is
still a valid step. The two four-point subsets then give opposite
answers and equal low words.

## A larger collision when hits are sparse

For each surviving position there is a 15-dimensional face of the
23-bit cube through it containing no excluded index. The replay
certified this simultaneously for the 8,388,094 survivors using
3,246 choices of eight fixed coordinates. Each choice costs at most
465 in weights \(49+i\) for coordinates \(0\le i<23\).
Project all 514 excluded indices onto the chosen coordinates. Every
index missing from that projected set lies on such a face. Repeating
until the only uncovered indices were exactly the 514 exclusions
verified the claim.

Take a face containing a prime. If it contains several, split at
any bit on which two prime indices differ and keep the smaller
nonempty group of primes. After at most \(\lfloor\log_2 r\rfloor\)
splits a single prime remains among the face's positions. Let S
be the free bits. Partition this smaller face by parity on S.
The signed difference of the two sums of squared multipliers equals
an odd fixed factor times
\[
                       \prod_{i\in S}(B^2-A_i^2).
\]
Its two-adic valuation is exactly \(\sum_{i\in S}(49+i)\), as checked
from the 23 inputs and also implied by the position congruences.
The total available weight is 1,380. Deduct 465 and then the largest
remaining weights for any extra splits. This gives pairs with counts
zero and one having identical input products through at least the
following number of bits above k.

| Assumed positive prime count at most | Matching bits starting at k |
|---:|---:|
| 1 | 915 |
| 2 | 844 |
| 4 | 774 |
| 16 | 637 |
| 128 | 439 |
| 1,024 | 250 |

The leading approximations can agree too. At least two bits are free
in each case, so each individual bit choice occurs equally often on
both sides. The product of the \(L_j\) alone is therefore exactly
the same integer T on both sides. Since \(L_{j+1}>2L_j\) and
\(L_0\ge2^{332192810}\), either product \(P_I\) satisfies
\[
       1<P_I/T\le \exp(2/L_0)<1+2^{-332192808}.
\]
Thus T is an admissible relative approximation to either input at
this precision. This bound allows approximation error and does
not assert equality of any rounded leading word.

## Replay

The quick check verifies the saved records by digest. The second
command recomputes both scans and compares every saved pair.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_window.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_window.py --replay
~~~
