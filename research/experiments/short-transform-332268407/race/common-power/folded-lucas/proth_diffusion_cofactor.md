# Diffusion by replacing a known divisor

## Protocol before ranking

A divisor p of N gives a hidden cofactor N/p. Encode each number by
15 bits, the nonsquare indicators modulo the primes from 5 through
59. Multiplication is XOR. Use the observed empirical distribution
F of divisor signatures as one forward noise step. Removing the
recorded factors gives cofactor signatures with distribution C.
Predict the signature of a fresh composite by adding a new independent
noise step to C. The diffusion score for signature x is proportional to

\[
             (F*C)(x)=\sum_y F(y)C(x\mathbin{\rm xor}y).
\]

Score once per signature, lowest first. Ties use increasing signature
then increasing index. Count repeated divisor records in training.
As a positive control, restrict the training pairs to those for
which both factors have equal signs on coordinates 0 and 9 within
their own signatures. Their products also have equal signs. The
planted safe target is to have unequal signs.

* Prize-size replay uses the [archived factor bands](proth_eta_band34.md)
  at exponent 332192807. Train on the 30–31-bit interval. Evaluate
  the 5,262,516 eligible labels on the 31–34-bit interval. Primary
  endpoint is fewer subsequently factored numbers in the safest 1%.
  Also check all ranks and the first 1/110000 of the list. A later
  factor is a composite certificate. Surviving a band gives no
  primality label.
* Reduced experiment uses odd m and N = 1 + (6t+5) 2^m. Use 8192
  t values per exponent. Train on factors above 4096 through
  65536 of labels surviving 4096. Pool the factors separately in
  each block. Select 32 survivors per exponent after 65536.
  Test m = 151,153,...,213 at t starting at 142700317, then
  m = 341,343,...,403 at t starting at 168012881. Freeze both
  selections before testing primality by base-three Proth. Check
  each pick independently with FLINT.
* Compare with uniform sampling without replacement at each depth
  and exponent. Require at least 1.5 times the expected primes and
  one-sided p below 0.01 in each reduced block for further work.
  Measure how quickly repeated independent draws of the empirical
  noise mix. These bounds apply only to the specified diffusion law.

[Reproduction code](proth_diffusion_cofactor.py)

## Results

The two small sets gave **214 primes in 2,048 picks**. Matched
random selection predicted **210.837**, with a central 95% range
of 185–238. Per-exponent hypergeometric distributions convolved
across the 64 exponents give a one-sided tail of 0.41835.
Both blocks missed the advancement criteria. An independent replay
with explicit quotients, base-27 Proth checks and integer probability
polynomials matched the selections and counts.

| Block | Eligible | Actual primes | Picks | Primes found | Random expectation | Upper tail |
|---|---:|---:|---:|---:|---:|---:|
| Test | 39,791 | 5,378 | 1,024 | 141 | 138.415 | 0.41939 |
| Replication | 39,664 | 2,805 | 1,024 | 73 | 72.422 | 0.48945 |

Each candidate has \(6t+5<2^m\) and \(N=17\bmod24\). Proth's
theorem gives sufficiency of \(3^{(N-1)/2}=-1\bmod N\), and Euler's
criterion gives necessity. The independent replay can also use 27
because its Legendre symbol is the cube of that of 3.

A separate one-thread timing run included the sieve, selection and
2,048 complete primary tests. It omitted planted controls, evaluation
of unselected inputs and independent proof checks. The median of
three runs was 0.27549 CPU seconds for diffusion and 0.22223 for
uniform selection, a **1.24× cost ratio**. The uniform draw with
NumPy seed 202612172 gave 211 primes. This timing concerns the
reduced examples.

## Factor tests at the real exponent

For \(M=332192807\), take \(n_t=1+(2+3t)2^M\). Train on the
178,659 factor incidences with \(2^{30}<p<2^{31}\) in the first
\(2^{26}\) indices. A positive event in this evaluation means a
factor found later. Lower counts are better. Every affected number
counts once. The follow-up [extension](proth_diffusion_extension.py)
uses the same scores in a disjoint index range. The ranking was
hashed before running a fresh scan on that range.

| Evaluation | Population | Later composites | AUC | Safest 1% | Observed | Uniform expected | Central 95% | Lower tail |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Prior prefix archive, \(2^{31}<p<2^{34}\) | 5,262,516 | 463,838 | 0.499462 | 52,625 | 4,661 | 4,638.37 | 4,512–4,766 | 0.64032 |
| Fresh extension, \(2^{28}<p<2^{30}\) | 17,415,548 | 1,109,072 | 0.499943 | 174,155 | 11,052 | 11,090.69 | 10,892–11,290 | 0.35367 |

AUC uses increasing signature to break equal scores and half
credit within a signature. The most selective cuts gave 5 factors
in 47 picks against 4.143 expected, then 9 in 158 against 10.062.
Both cuts are inside one signature, so candidate index decides
which tied labels are chosen. The planted control recovered every
requested unequal-sign target. It checks the encoding and score
direction. The actual prime labels of survivors remain unknown.

## How much can reversing the diffusion concentrate a selection?

Consider starting uniformly on one evaluation population of size n.
Each forward step XORs in the signature of an independent training
factor. The reverse sampler can start at **any** terminal signature
or mixture of signatures and uses the exact time reversal of this
forward law. This question differs from the direct score ranking
above, which sorts the original signatures.

Let \(S(x)\) count candidates per signature. Let \(K_d=F^{*d}\)
using integer counts, with XOR convolution. Given terminal value z,
the exact posterior probability of any original label i is
\[
       \Pr(i\mid z)=
       \frac{K_d(z\oplus x_i)}{(S*K_d)(z)} .
\]
Every signature occurs, so the maximum ratio to a uniform pick
over all z and i is exactly
\[
       L_d=\frac{n\max K_d}{\min(S*K_d)} .
\]
This bounds enrichment of **any** event, including primality, by
summing over labels. Mixing endpoints cannot increase the maximum.
Each further step makes each posterior a convex combination of
earlier posteriors. Hence \(L_3\) bounds all depths at least three.
For the particular event of surviving the tested interval, substitute
the survivor histogram for S in the numerator convolution and
maximize the resulting conditional survival probability over z.
The last two columns give that gain even with access to all
outcomes in the interval.

| Steps | Prefix \(L_d\) | Extension \(L_d\) | Best prefix survival ratio | Best extension survival ratio |
|---:|---:|---:|---:|---:|
| 1 | 3.120110 | 3.119517 | 1.000239423 | 1.000105510 |
| 2 | 1.184334 | 1.184333 | 1.000000863 | 1.000000445 |
| 3 | 1.000042609 | 1.000042600 | 1.000000005 | 1.000000003 |

Integer Walsh transforms give the full counts. Direct dot products
check the maximizing endpoints. The three-step fraction on the
extension is \(3030961378887156180/3030832265505608759\). The
bound assumes this noise law and an unmodified reverse transition
at each step. A generator with other information at each transition
requires a separate test.

## Updated arithmetic checkpoint

The [native scan](proth_eta_band34.cpp) with the new `--wide`
option evaluated the possible factor of every label for each of
39,769,185 primes in the new interval. The first scan took 2.19
seconds on one low-priority CPU thread. Write
\(h=-2^{-M}\bmod p\). For \(p>2^{28}\), take
\(j=(2-h)p\bmod3\) in \(\{0,1,2\}\) and \(t=(h+jp-2)/3\).
This is the unique possible index if \(t<2^{28}\). It accounts for
multipliers larger than p. The old prefix of 401,965 factor records
matched byte for byte, as did the legacy 30–31-bit mode on its
178,659 records.

The extension had 1,205,179 factor records on 1,164,410 distinct
indices. FLINT primality and a separate positive modular power
verified every record. Among the prior live labels, 1,146,212
records covered 1,109,072 indices. These eliminations came from the
sieve. The ranking consumed the results for evaluation.

For the [prior cross-check](proth_cm58wraplogcross.md), the seven
shared quadratic indices 28, 62, 66, 129, 186, 234 and 265 now have
explicit respective divisors 620133203, 722428607, 894468167,
403400801, 575298389, 472693519 and 272609863. All seven were
already counted as composite. Reusing the new records on the
quadratic list removed another 1,151 labels, one shared with the
wide list.

| Population | Before | After |
|---|---:|---:|
| Wide | 22,214,529 | 21,105,457 |
| Quadratic | 11,180,648 | 11,179,497 |
| Surviving in both | 71 | 70 |
| Distinct candidates | 33,395,106 | 32,284,884 |

The distinct list shrank by **1,110,222**. This gives a factor of
1.03439 in prime density for a uniform draw on this union if it
contains any primes. Neither a winning prime nor a new discovery
time follows from this ratio.

## Replay

Run the two scripts from this directory. Both operate in memory.
The second script exposes `extension_masks()` to regenerate the
packed wide bits and unpacked quadratic flags, with assertions for
the frozen input, all extension records and both output digests.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_cofactor.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_extension.py
~~~

