# Full-size Proth square with three transform passes and local carries

At \(j=24,\ N=1+721\cdot 2^{332192812}\), this CPU implementation
completed the first two squarings that require modular reduction.
Every digit of both results passed an independent integer check.
The new layout moves **1.770 GB per step** under a model charging
the input, output, transform arrays and carry data. It saves 37.8%
against five transform passes with the same endpoints.

On this CPU the two runs used 3.17 to 3.68 seconds per step. The
[short signed reduction](grid_parallel_pelldiskmiddenseproof.md#two-full-size-proth-steps)
was about four times faster. An actual GPU measurement is still needed
to assess the three-pass layout there. Candidate selection remains the
dominant open problem.

[Native implementation](grid_parallel_pelldiskmiddensetiles.cpp) ·
[Replay](grid_parallel_pelldiskmiddensetiles.py) ·
[Five-pass transform](grid_parallel_pelldiskmiddensetime.md)

## One extra digit for every multiplier

Use \(L=2^{24},\ n=2L,\ q=332192812,\ C=2^q,\ N=1+kC\),
where k is any positive odd integer below \(2^{32}\). Set
\[
 e_i=\lceil qi/L\rceil,\quad W_i=2^{e_i},\quad B_i=W_{i+1}/W_i .
\]
The widths are 19 and 20. Store the residue x in the scaled form
\[
 V=\sum_{0\le i<L}x_i W_i+tC=Cx\bmod N,\qquad
 |x_i|\le B_i/2+1,\quad |t|\le(k-1)/2 .
\]
This covers every residue. With the bias
\(\sum_{i<L} W_{i+1}/2\) and \(t\) shifted up by \((k-1)/2\),
the ordinary mixed digits span \([0,kC)\). For the one additional
value \(kC\), use the maximum shifted t and let the most significant
shifted digit equal its radix, with all lower shifted digits zero.

Set \(x_L=t\) and pad through index \(n-1\) with zeros. Over the
[Goldilocks field](grid_gold_transform.hpp) with \(p=2^{64}-2^{32}+1\),
take a length-n cyclic square of the array \(x_i W_i\bmod p\).
The only wrapped term is \(t^2C^2\) at index zero. Remove it in the
field and retain \(t^2\) separately. Divide each output by \(W_i\)
in the field, using \(2^{192}=1\bmod p\). This recovers
\[
 f_i=\sum_{a+b=i}x_ax_b\,2^{e_a+e_b-e_i},\qquad 0\le i<n.
\]
Each weight is 1 or 2. Terms with one index L have weight 1.
The Cauchy–Schwarz bound on the terms with both indices below L,
plus the two cross terms, gives
\[
 |f_i|\le 2\sum_{a<L}(B_a/2+1)^2+2^{32}(2^{19}+1)
 =7843772254839111680 < p/2 .
\]
Thus one centered field value gives each exact coefficient. The
bound holds throughout the supported power-of-two lengths from
64 to \(2^{24}\) with \(19L\le q\le19.9L\). The largest upper
bound there is 8,533,904,198,459,195,392.

For a binary power step choose \(s=1\) or 3. Set
\[
 u_i=s(f_{L+i}-k f_i),\qquad
 Y=st^2 C+\sum_{i<L}u_i W_i .
\]
Since \(W_{L+i}=CW_i\) and \(kC=-1\bmod N\), we have
\(CY=sV^2\bmod N\). Consequently Y represents \(sx^2\) in the
same scale. Before multiplication by s the difference fits a signed
96-bit word. Afterward \(|u_i|<2^{97}\).

## Local carries with no serial repair between chunks

Use chunks of 64 digits. At every right edge e, including L, prescribe
the outgoing carry independently of all earlier chunks by
\[
 h_e=\left\lfloor \frac12+
          \sum_{i=e-6}^{e-1}u_i W_i/W_e \right\rfloor .
\]
The code uses five floor shifts and one rounded shift, which give
this exact integer by nesting divisions by powers of two.
Set \(z=st^2+h_L\), choose \(b=\lfloor(z+(k-1)/2)/k\rfloor\),
take \(t'=z-kb\), and prescribe \(h_0=-b\). Thus the top correction
only needs the last six coefficients and one small division.

For each interior step take \(h_{i+1}\) to be the nearest integer
to \((u_i+h_i)/B_i\) with ties toward positive infinity. At the end
of each chunk use the prescribed edge instead. Return
\(x_i'=u_i+h_i-B_i h_{i+1}\). Summation cancels the interior carries
and the new state equals \(Y-bN\) exactly.

All carries have magnitude below \(2^{80}\) since every radix is at
least \(2^{19}\), and the top term \(st^2<2^{64}\). For a final
digit of a chunk, compare its incoming carry with the exact real
sum of the previous five contributions in units of that digit.
The earlier carry contributes at most \(2^{80-95}\). The five
roundings contribute less than \(1/(2(1-2^{-19}))\) in total.
The discrepancy is strictly below one. The prescribed edge therefore
leaves this digit within \(B_i/2+1\), including long runs of ties.
An interior digit already satisfies \(B_i/2\). This proves closure
for arbitrarily many steps.

## Transform layout and logical traffic

Let \(n=ab\) with \(a=4096,\ b=8192\) and
\(\omega=7^{(p-1)/n}\bmod p\). For each x below b transform indices
\(x+br\) over r using the root \(\omega^b\), then twist output u by
\(\omega^{xu}\). For each u the second pass transforms its b entries
in x using \(\omega^a\), squares the spectrum and inverts within the
same tile. This gives frequencies \(u+av\). The third pass undoes the
twist and the first transform, normalizing by \(nW_i\). Indices
\(i,i+L\) share the same x and hence the same final tile.

The outer tile has 32 KiB of field data and the middle tile 64 KiB.
Counting a tile read and write once assumes that its scratch fits
locally. With an r-byte raw pair, logical bytes per step are
\[
 8(L+1)+4\cdot 8n+r(2L+6L/64).
\]
The four transfers are the two intermediate arrays, each written
and read once. The last term includes a six-entry left overlap per
chunk, with the first chunk obtaining the wrap correction instead.
The model allows reuse of the last six entries within a chunk.
The implementation stores both field elements, using \(r=16\).
Storing the signed difference before multiplying by s would give
\(r=12\). The latter is a space estimate.

| Layout | GB/step | Required GB/s over 365 days |
|---|---:|---:|
| Three passes, separate field elements | 1.770 | 23.31 |
| Three passes, packed difference | 1.629 | 21.46 |
| Five passes, same separate endpoints | 2.844 | 37.45 |

The five-pass comparison adds two complete 16n-byte passes to the
first row. The schedule uses 415,259,278 combined steps. At 320 GB/s
the first row alone accounts for 5.53 ms per step. This estimate
excludes strided transaction overhead, scratch spills, setup, buffer
copies at API boundaries and checks. The code generates phase factors
arithmetically. The transforms still need 838,860,800 radix-two
butterflies per step and substantial field arithmetic.

## Verification

The reduced tests compared 600 steps against GMP over five lengths
and three width schedules. They included both digit extremes and odd
multipliers through \(2^{32}-1\). Six complete reduced powers matched
GMP at the saved witness and final residue. The independent suffix
verifier accepted only \(q=1216,j=165\) and \(q=1252,j=286\).
Both additional endpoint residues and their neighbors passed.

For the production run, start from the exact \(3^{721\cdot 2^{18}}\)
and convert to the scaled digits. After each step the replay
independently reconstructs the signed integer V and computes the
ordinary residue v with the signed GMP update. It checks
\(v+721V=0\bmod N\). The low words are included for reproducibility.

| Step | First CPU s | Second CPU s | Low 64 bits of ordinary residue |
|---:|---:|---:|---|
| 19 | 3.281914 | 3.285323 | 7cc20a43a9223baf |
| 20 | 3.173618 | 3.677549 | d44ca5b6c858542b |

Each call includes plan setup and buffer allocation. Conversion and
verification are outside the timer. Omit --full for the reduced tests.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensetiles.py --full
~~~
