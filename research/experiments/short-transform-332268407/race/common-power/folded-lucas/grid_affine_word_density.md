# Does divisibility of the column index improve the odds?

In the [shift grid](grid_affine_word_shifts.md), let \(g=v_2(k)\).
After the earlier screen the 16 columns with \(g\ge15\) contained
1,091 survivors. Testing them to \(2^{25+g}\) eliminates **229**
more, leaving **862**. The conditional model predicted 853.44.
Its largest density correction for these five groups at entry is
**1.01221×**. The large automatic gaps between possible trial primes
come with many possible residues at each eligible prime.

[Independent sieve and local products](grid_affine_word_density.py)

## Computing the correction

For \(n=1+2^{16k}b^D\), \(D=2^{24}\), take \(r=\gcd(D,p-1)\)
and \(c=(p-1)/r\) at an odd prime p. The equation in b has r
solutions modulo p when
\[
               2^{16\cdot2^g c}=(-1)^c\bmod p
\]
and zero otherwise. The D-th powers in the multiplicative group
have order c and each has r preimages. The odd part of k acts
bijectively on the r-th roots of unity and fixes both signs.
Also \(p=1\bmod 2^{g+6}\) is necessary by the
[order of the radix](grid_affine_word_shifts.md#an-exact-spacing-rule).

For a band starting at \(g_0\), square \(2^{16\cdot2^{g_0} c}\)
successively modulo p. If it first equals 1 at valuation j, then
for odd c only \(g=j-1\) can qualify, provided \(j>g_0\).
For even c every \(g\ge j\) qualifies. This classifies all applicable
columns in a single pass over each prime. The segmented sieve strikes
progression indices in chunks of at most \(2^{18}\) bytes. Its
auxiliary small-prime sieve needs at most \(2^{22}+1\) bytes.

Assume residues of b mix uniformly at each new prime and independently
between primes. If \(2^a\) is the completed screen, the modeled
survival through \(2^h\) and correction to the conditional prime
density are
\[
 S_g(a,h)=\prod_{\substack{2^a<p\le2^h\\p\ \mathrm{qualifies}}}
          (1-r/p), \qquad C_g(a,h)=\frac ha S_g(a,h).
\]
The factor \(h/a\) uses the Mertens approximation for the inverse
survival of ordinary integers over the same range. The estimate for
an entrant is \(28.39506469\,(a/23) C_g(a,h)/\log(n-1)\), with a
generic tail after h. Once a candidate passes the actual new screen,
start the forecast at that new cutoff. Applying the same product
again would count the newly detected composites twice.

## Screen at \(h=25+g\)

The two rightmost columns cover the independent direct checks of
the 16 deep columns. At the other valuations this replay computes
the residue products only.

| g | a | h | Survival \(S_g\) | Correction \(C_g\) | Predicted count | Retained |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 23 | 26 | 0.886321 | 1.001928 | — | — |
| 2 | 23 | 27 | 0.852215 | 1.000426 | — | — |
| 3 | 23 | 28 | 0.820522 | 0.998897 | — | — |
| 4 | 23 | 29 | 0.786200 | 0.991296 | — | — |
| 5 | 23 | 30 | 0.760425 | 0.991858 | — | — |
| 6 | 23 | 31 | 0.738675 | 0.995605 | — | — |
| 7 | 23 | 32 | 0.733236 | 1.020154 | — | — |
| 8 | 23 | 33 | 0.704850 | 1.011306 | — | — |
| 9 | 23 | 34 | 0.694002 | 1.025917 | — | — |
| 10 | 23 | 35 | 0.639923 | 0.973796 | — | — |
| 11 | 23 | 36 | 0.541967 | 0.848296 | — | — |
| 12 | 23 | 37 | 0.606370 | 0.975465 | — | — |
| 13 | 23 | 38 | 0.630342 | 1.041434 | — | — |
| 14 | 23 | 39 | 0.528278 | 0.895776 | — | — |
| 15 | 32 | 40 | 0.797310 | 0.996638 | 409.82 | 412 |
| 16 | 32 | 41 | 0.786231 | 1.007358 | 227.22 | 231 |
| 17 | 32 | 42 | 0.760904 | 0.998687 | 111.85 | 114 |
| 18 | 32 | 43 | 0.746087 | 1.002555 | 56.70 | 57 |
| 19 | 32 | 44 | 0.736150 | 1.012207 | 47.85 | 48 |

Giving all 19 groups the earlier common entry depth \(a=23\)
instead, the maximum correction is 1.24964 at \(g=17\). Those
high-valuation columns already passed the earlier deeper screen.
With the actual entry depths, the largest correction over all 19
groups is 1.04143 at \(g=13\). Among the five deep groups the
correction ranges from 0.99664 to 1.01221.

The [earlier census](grid_affine_word_orbits.py) gives 8,924,558
entrants by g. Weighting the survival column by those group counts
predicts 7,572,608.17 remaining across the grid. The [extended
sieve](grid_affine_word_bands.md) retained 7,572,086.
All 81 bases are below the first prime in
the extension. Uniform mixing is an assumption about this short
sample. The calculation checks finite prime bands and leaves
primality at the prize size open.

## Independent checks of the 16 deep columns

The replay enumerated 589 complete small-field root counts and
compared all 8,048 primes in the 128-spaced progression from
\(2^{23}\) through \(2^{24}\) with FLINT. For every deep cell
through \(2^{36}\), independent FLINT prime enumeration and direct
modular powers gave the same answer as the progression sieve.
The sieve matches \(b^D\) against \(-2^{-16k}\bmod p\) for each
active group and verifies each match by direct substitution.

| Trial cutoff | Counts for g = 15, 16, 17, 18, 19 | Total |
|---|---|---:|
| \(2^{32}\) | 514, 289, 147, 76, 65 | 1,091 |
| \(2^{36}\) | 458, 266, 130, 71, 58 | 983 |
| \(2^{40}\) | 412, 236, 117, 65, 52 | 882 |
| \(2^{25+g}\) | 412, 231, 114, 57, 48 | 862 |

Conditioning on the actual counts at the start of each interval,
the model predicted 971.58 at \(2^{36}\) and 884.17 at \(2^{40}\).
For reproducibility the final sorted list of decimal b and k,
comma-separated with a newline per pair, has SHA-256 digest
`cee004607be984780c433a02bbbe873758531d3b99397c81430f4e850bb87d0c`.

The replay extends the local products to \(2^{42}\) for g = 15
and 16, giving respective extra corrections 0.999660 and 0.999871.
For g = 17 to 19 the modeled tail starts at the final screen.
Under independent hits the modeled chance across all 862 is
**0.01858%**. Assigning the highest modeled rate to all 56 tests
allowed in the [optimistic transfer scenario](grid_affine_word_shifts.md#what-the-odds-assume)
gives **0.00129%**.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_density.py
~~~
