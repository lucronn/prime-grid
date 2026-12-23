# Quarter-step characters of conjugate Gaussian remainders

## Protocol before evaluating the feature · December 22, 2026

Use the two [public quotient panels](gfn_discovery_carry_signs.md)
after screening below 2,048. Odd-core power 8 has 202,126 jobs and
12,649 certified primes. Shifted power 16 has 140,316 jobs and 4,399
certified primes. Regenerate both panels and their predecessor proofs.
Use only their validation labels. Check distinct odd parts and compare
with extending the small-factor screen to 4,096.

For base \(C\) and power \(n\), let \(M=C^{n/2}\), \(P=M^2+1\),
\(W=\operatorname{odd}(C)^2\), \(E=(P-1)/(2W)\) and
\(L=\lfloor\log_2 E\rfloor\). Start from 3 and append
\(\lceil L/4\rceil\) bits after the leading one in E.
Consider only the final three transitions \(r'=3^u r^2\bmod P\).
For each of four states reduce \(r\) by nearest Gaussian division
modulo \(\pi=1+iM\). Set
\[
h=\operatorname{round}(r/P),\quad k=\operatorname{round}(Mr/P),\quad
A=r-h-Mk+i(k-Mh).
\]
This gives \(A\equiv r\bmod\pi\), \(0<N(A)\le P/2\). Record
the exponent of \(i\) in
\[
\frac{\chi_4(N(A'))}{\chi_4(3)^{2u}\chi_4(N(A))^2}
=\frac{\chi_4(\overline A')}{\chi_4(3)^u\chi_4(\overline A)^2}.
\]
Here \(\chi_4\) is the Gaussian fourth-power symbol at \(\pi\).
The unbarred ratio equals one by the recurrence. Pack the three
exponents in time order from the low end in base four. Nonunits
stay in the ordinary proof path. For an upper bound allow their
entire class as a separate omission choice. At a prime the strict
norm bound rules this class out.

* **Lossless check.** Determine exact word counts at every certified
  prime directly using Euler powers of the conjugates in the field,
  with \(i=M\). Independently cross-check sampled prime words by
  [Gaussian reciprocity](gfn_quartic_triples.py) on the integer
  norms. Test Jacobi signs there. Full coverage of the 64 regular
  words on a panel rules out any lossless omission by this word
  alone there.
* **Cost and selection check.** Grant free extraction and a quarter
  test per omitted job. With fractions b of jobs omitted and a of
  primes lost, ideal primary work per retained prime divided by
  the baseline is \((1-.75b)/(1-a)\). A 1% saving requires
  \(S=75b-99a\ge1\). Give an oracle all the labels and a common
  arbitrary table of omission probabilities for each word, including
  nonunits. Bound the maximum of \((3S_8+S_{16})/4\). Any table
  successful on both must reach one here. Repeat using the omitted
  fraction among composites in place of b for rare-prime sensitivity.
  Stop this route if either upper bound falls below one. Any apparent
  pass needs a full census and independent replication. This only
  tests one fixed checkpoint and one common word table.
* **Sampling plan.** Take 6,144 and 2,048 independent draws with
  replacement by ascending row index in panel order with one PCG64
  stream. The seed from 16 operating system random bytes before
  testing is hexadecimal 92995a2933eee1e65e2d4e0a2290bb9b.
  Report both digests and the exact prime word histograms.
  Charge the test and replay CPU time. Use one low-priority thread.

## One-sided bound fixed before the run

Write the score per panel \(S_i=c_i b_i-d_i a_i\). Ordinarily
\(c_i=75,\ d_i=99\). For the rare-prime check with observed prime
fraction \(p_i\), use \(c_i=75/(1-p_i)\),
\(d_i=99+c_i p_i\). Fix \(y=1/375\), \(z_i=1-yc_i\) and
\(\lambda_i=-\log z_i\). Let \(m_i\) be draws in panel i and
\(m=\sum m_i\). Take one deterministic optimal table over the
**full finite populations**, breaking ties by retaining the word.
Such a table exists since the score is linear in omission probabilities.
Its omission counts \(X_i\) in the samples are binomial. Under
independent uniform sampling,
\[
\mathbb E\prod_i z_i^{X_i}
=\prod_i(1-yc_i b_i)^{m_i}
\le \exp(-y\sum_i m_i c_i b_i).
\]
Hence by Markov's inequality, with probability at least \(1-1/2000\)
the maximum true weighted score is at most
\[
\frac{\log 2000+\sum_j\max(0,\sum_i
 [\lambda_i X_{ij}-ym_i d_i a_{ij}])}{ym}.
\]
Here \(X_{ij}\) counts draws of word j and \(a_{ij}\) is its
exact fraction among that panel's primes. The positive parts
upper-bound the sampled expression for the fixed population
optimum by optimizing over every table on the sample. This is
an intersection test for existence of a good table.
A union bound gives 99.9% simultaneous coverage of the two
upper bounds under the draw model. Pseudorandom uniform draws
are the sampling assumption. The populations themselves can
be arbitrarily dependent. Use outward rational bounds for the logs.

## Results

Every regular word occurs on **proved primes in each panel**. The two
columns below count full predecessor certificates with independent
integer replay. The exact census is over the primes. The sample counts
in the next table include both primes and composites.

| Word range | Power 8, in order | Power 16, in order |
| --- | --- | --- |
| 0–7 | 183 216 189 206 163 180 199 196 | 79 83 78 65 83 54 67 71 |
| 8–15 | 230 198 211 209 190 213 196 194 | 52 91 73 75 58 63 74 61 |
| 16–23 | 194 201 213 190 203 181 214 187 | 57 70 70 68 65 76 47 70 |
| 24–31 | 184 197 196 170 194 212 200 189 | 62 62 67 60 70 73 60 60 |
| 32–39 | 219 182 206 205 185 185 213 193 | 69 64 91 61 70 51 74 59 |
| 40–47 | 177 196 193 198 214 206 221 210 | 65 68 68 79 68 88 77 82 |
| 48–55 | 207 201 209 173 199 185 178 207 | 69 74 78 63 77 66 62 73 |
| 56–63 | 184 188 197 195 206 209 214 196 | 60 71 66 56 75 60 81 70 |

| Test | Power 8 | Power 16 |
| --- | ---: | ---: |
| Survivors of the 2,048 screen | 202,126 | 140,316 |
| Proved primes | 12,649 | 4,399 |
| Minimum regular word frequency among primes, count | 163 | 47 |
| Draws with replacement | 6,144 | 2,048 |
| Nonunit draws | 2 | 0 |
| Prime draws checked by both character calculations | 355 | 73 |
| Disagreements | 0 | 0 |
| Extra composites removed by screening to 4,096 | 16,311 | 11,268 |

At a prime we used independent powers of 3 for all four residues,
centered each residue at \(x\in[-M^2/2,M^2/2]\) and rounded \(x/M\)
to b, breaking ties toward zero. This equals rounding \(Mx/P\)
because \(x/M-Mx/P=x/(MP)\) has magnitude below \(1/(2M)\).
Only exact ties in the mesh of \(1/M\) can change and the correction
always moves toward zero. The conjugate maps to \(x-2Mb\) in
the prime field. Euler powers at exponent \((P-1)/4\) gave the
four phases and the phase of 3. For sample scoring we used the
original nearest-coordinate reduction and Gaussian reciprocity
on the norms. The first norm only needs its Jacobi sign, and
\(\chi_4(3)^2=-1\) follows from \(P=5\bmod12\).

The outward bounds on the 3:1 weighted score are **0.542002507**
for all jobs and **0.670192653** under rare-prime sensitivity,
with simultaneous coverage of at least 99.9% under the sampling
assumption. A separate numerical calculation from the histograms
with natural logs gave 0.540914 and 0.669104 before outward
relaxation. Positive sample terms occurred only at 5, 39, 40
and 64, plus 27 in the sensitivity check. Word 64 denotes a
nonunit, allowed free omission in the bound. Even a rule selected
with all labels cannot meet the one-percent criterion on both
finite panels at this confidence level. For the panel with score
at most U below one, the savings percentage is
\(S+(S-1)a/(1-a)\le U\) when some primes are retained. This
also limits policies with randomized decisions conditional
only on the common word.

The [implementation](gfn_quartic_conjugates.py) used 1.899 CPU
seconds to prepare both panels. The full label and proof replay
cost 11.260 and 28.927 CPU seconds. The direct prime-only field
checks cost 1.187 and 1.959 CPU seconds. Prefix and norm scoring
of the two samples took 2.057 and 1.737 seconds, about 335 and
848 µs per draw. The complete reduced-size label and replay
averaged 56 and 206 µs per job. These timings compare these
implementations on the small panels only.

At target size even the cheaper form would require the first
Jacobi sign and three Gaussian fourth-power evaluations on
integers up to the candidate bit length, plus four nearest
reductions. The unoptimized Euclidean loop has a worst-case
linear number of divisions in the bit length because each
nearest remainder norm is at most half its predecessor.
At 5% omissions a perfect screen would save 3.75% of primary work
before costs. A 1% net saving requires the omitted-prime fraction
to be at most \(2.75/99\) even at zero overhead. The empirical
ceiling already grants free arithmetic, free checkpoints and free
replenishment of missed candidates. Retire this common table.
Base-dependent rules, new word definitions and actual large
powers require independent evidence. No T4 saving is credited.

## Reproduction

Run in the project directory with assertions enabled.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_quartic_conjugates.py
~~~

The run used 49.47 user and 1.28 system seconds in 57.24 seconds
elapsed. Peak resident memory was 244,269,056 bytes. No GPU or
network use. SHA-256 in power 8 then power 16 order follows.
Draw indices are little-endian signed 64-bit values. Prime bases
are the archived d values in ascending order as little-endian
unsigned 64-bit values. Words are unsigned bytes in draw or
ascending prime-base order.

~~~text
indices
cf4c5e3487e145e262a48c9da7741f9949955faf6d0036389bd05c1c40cc4019
4364f95b52b331962bc670a097e80d86fac8b87bcbb21c778295777476872651
draw words
6d329480cadf0f84d33b50c050e9b71857c59ad4c1c5337d646eab8dfdd49e44
9f9944b77ad720e4ddbc88343b6ce05429f5d15789a51120e4023593d9d4df97
prime bases
94f12d2d7aae928ab65e45138ae37a77f650c13b8001215c66df5aeb9fb91c2f
331d31bd6b390fba0ba0ba71f802e90e50fb161942811d7f399367aaa540fec1
prime words
6f8dd2601c40581e7b7ebc28d895ac2d9a38f0a19006d0aad7ad2fe650926c0f
b83f24f3484bb86622eecc54a3dd3bbc4a5092760b95d0d475b7dc8dfa2d6b67
~~~

