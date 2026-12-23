# Reaching the square root with 37 binomial comparisons

The existing **5,262,516** screened Proth candidates can use **31 stages and 37 comparisons** on a complete path. The first seven comparisons are deterministic modulo \(n^2\). The remaining 30 use the same upper argument \(n-1=2^{332192807}(2+3t)\) and the smaller modulus \(n\). Randomizing the **index** works for repeated prime factors as well as simple ones.

The chance that any composite in this fixed batch passes its designated stage is at most \(8.358\times10^{-16}<2^{-50}\) over the index draws. Genuine primes always pass. No fresh population or assumption on factor frequencies enters this error bound. Rejecting a candidate proves compositeness. A survivor still gets a base-three Proth proof and independent repeat. [31-bit population](proth_eta_band31.md) · [Executable checks](proth_eta_jumps.py)

The model allows **640.6 ms per comparison** at a flat price. The first index is \(2^{38}\), and ordinary multiplication of that many terms already exceeds the allowance. Computing a coefficient or deciding the congruence from the label at that price remains open.

## A bound on paired local passes

For an index \(x<n\) put
\[
F_n(x)=(-1)^x\binom{n-1}{x}=\prod_{i=1}^x(1-n/i).
\]
A randomized comparison passes if \(F_n(x)=1\bmod n\). Whenever a prime \(p\mid n\) exceeds \(x\), every term equals 1 modulo \(p^{v_p(n)}\). In particular prime inputs pass because every scheduled index is smaller than every input.

Fix \(p^e\parallel n\), let \(u=n/p^e\), assume \(x<p^2\) and set \(K=\lfloor x/p\rfloor\). Only the denominators \(jp\) with \(1\le j\le K<p\) can contribute locally. Thus
\[
 F_n(x)\equiv
 \begin{cases}
 \prod_{j=1}^K(1-u/j) & e=1\\
 1-p^{e-1}uH_K & e\ge2
 \end{cases}
 \quad(\bmod p^e),\qquad H_K=\sum_{j=1}^K 1/j.
\]
For \(e\ge2\) every cross term contains \(p^{2e-2}\), a multiple of \(p^e\).

Call \(K\) good when its local value equals 1. For any \(1\le h<p\), **at most \(h-1\)** positions \(K\) with \(0\le K<K+h<p\) can have both \(K\) and \(K+h\) good. For \(e=1\), cancel the initial product equal to 1. Then \(K\) must annul
\[
 \prod_{j=1}^h(K+j-u)-\prod_{j=1}^h(K+j).
\]
It has degree \(h-1\) and leading coefficient \(-hu\ne0\bmod p\). For \(e\ge2\), the difference \(H_{K+h}-H_K\) must vanish. After multiplying by \(\prod_{j=1}^h(K+j)\) the polynomial has the same degree and leading coefficient \(h\ne0\bmod p\). Both root bounds apply to the entire interval, even when two local passes arise from different integer indices.

## Probe rules

An interval \((a,b]\) in bit depth targets a fixed prime \(2^a<p\le2^b=Y\). Choose width \(w\le2a\), \(R=2^{w-1}>Y\), and draw
\[
 X=R+2^{a-1}U,\qquad 0\le U<2^{w-a}
\]
uniformly. Each possible \(K=\lfloor X/p\rfloor\) has probability at most
\[
 \frac{\lceil p/2^{a-1}\rceil}{2^{w-a}} \le \frac{3p}{2R}.
\]
All indices are below \(2^{2a}<p^2\). The random probes can also detect a divisor beyond \(Y\) early. This only removes composites.

**Paired probe.** Compare at \(X-Y\) and \(X\). Their quotient indices differ by either \(j=\lfloor Y/p\rfloor\ge1\) or \(j+1\). The separation bound gives at most \((j-1)+j<2Y/p\) possible good endpoints for a joint pass. Thus the miss probability is below \(3Y/R\). With \(w=2a\) and \(b=2a-75\) this is \(3/2^{74}\). For \(b=2a-39\) two independent pairs give at most \(9/2^{76}\).

**Single probe.** Compare only at \(X\), taking \(w=b+223\le2a\). Write \(L=R/p\ge2^{222}\). All possible quotient indices lie in at most \(L+2\) consecutive positions. Partition these into blocks of at most \(D=2^{74}<p\) positions. The count of good positions is at most the number of blocks plus the number of pairs of good positions in the same block. For all the blocks **together**, each separation \(1\le h<D\) accounts for at most \(h-1\) pairs. The good count is therefore at most
\[
 \left\lceil (L+2)/D\right\rceil+\frac{(D-1)(D-2)}2
 \le L/D+2+D^2/2 .
\]
Multiplying by the largest atom gives a miss bound of
\[
 \frac32\left(\frac1D+\frac{2+D^2/2}{2^{222}}\right)<\frac3{2^{74}}.
\]

## Fixed schedule

| Starting depth | Ending depth | Comparisons |
|---|---|---:|
| 31 | 38, 45, 52, 59, 66, 73, 80 | 7 exact |
| 80 | 121 | 4 in two independent pairs |
| 121 | 167, 259, 443 | 6 in three pairs |
| 443 | Repeat \(b=\min(2a-223,166096418)\) | 20 single |

At each exact endpoint \(b\), use the [harmonic comparison](proth_eta_harmonic.md) \(\binom{n^2-1}{2^b}=1\bmod n^2\). It detects \(2^a<p\le2^b\) unless \(p\) divides the reduced numerator of \(H_j\), \(j=\lfloor2^b/p\rfloor\). Here \(1\le j\le127\). The replay factors all 127 numerators, verifies each prime and the full product, and checks each of the 343 prime factor records against each endpoint. No such factor meets both \(p>2^a\) and \(\lfloor2^b/p\rfloor=j\). This short exact prefix uses a finite calculation specific to the selected cutoffs.

At 36 comparisons the maximum depth in the replay's scheduling rules is 115,343,583, short of the required endpoint. To check this, let \(A_0=31\). At cost \(i\), maximize over \(A_{i-1}+7\) and, for positive \(r\) with nonnegative subscripts,
\[
 2A_{i-2r}-v-2,\qquad 2A_{i-r}-3(v+1)-1,\qquad
 v=\lceil73/r\rceil .
\]
These are optimistic depth caps for the exact, paired and single rules. They grant exact increments of seven everywhere and allow additional repetitions without charging any extra margin for the grid. Monotonicity in the previous depth suffices for the recurrence. The selected 37 comparisons meet the target using only the proved increments. Other binomial criteria could change this minimum.

Use a shared string of 57,671,903 uniform random bits for the first draw at each randomized stage, taking as many initial bits as \(w-a\) requires. Draw another 80 independent bits for the second pair at depth 80. The strings total 7,208,998 bytes rounded up. For each composite, fix its least prime divisor and the scheduled interval containing it **before** drawing any randomness. A missed composite must pass these predetermined comparisons. They depend only on the input and the draws, regardless of its results at earlier stages. A union bound over labels gives
\[
 \Pr(\text{any missed designated crossing})\le \frac{3\cdot5262516}{2^{74}}<2^{-50}.
\]
The final endpoint suffices since every input is below \(2^{332192835}<2^{2\cdot166096418}\). The largest index is below \(2^{166096641}\), far below the smallest input.

## Time and index size

Retain the [joint stage-entry assumption](proth_eta_harmonic.md) with entry rates bounded by \(\min(1,34.1/a)\), and 0.05 overrun allowance. Outside the missed-crossing event the actual workload is bounded by the ideal survivors' workload. Reserve 1,000 seconds of setup and two [full tests](shift_budget.json) of 2,256,001 seconds each. This leaves 27,022,998 seconds for every screening cost combined. Under the [prime-event assumptions](proth_eta_stages.md), the modeled lower estimate after the overrun and random-index allowances is above 53.03%.

| Unit charged per comparison | 95% upper budget in units | Allowable seconds per unit, rounded down |
|---|---:|---:|
| One call | 42,181,379 | 0.64063 |
| Two units for the first seven squared-modulus calls, one thereafter | 67,834,474 | 0.39836 |
| One unit for each bit of index width, charged again on each call | 13,985,746,973 | 0.0019321 |

For the third row, use \(b+1\) for the exact index \(2^b\) and \(w\) for each randomized index, including the paired lower one. The calculation charges **index bit length**. A computation linear in the index itself would already need 274,877,906,944 steps at the first endpoint. For a full-path price \(W\), the [exponential moment bound](proth_eta_gates.md) uses \(\lambda=1/(256W)\) for the first two rows and \(\lambda=1.25/W\) for the third. These are model prices, with no measured near-linear coefficient procedure.

A separate schedule keeps the prefix up to 443 and advances by \(\lceil a/5\rceil\) per single probe thereafter, shortening the final step. This gives 82 stages and 88 comparisons. It still meets \(b+223\le2a\). At 10 ms per comparison plus 6.78969 ms per bit of **certified depth added** charged once per stage, the overrun cap is 26,507,394 seconds with 515,604 seconds spare. This pricing requires reuse across indices. Each single probe can use the same shared random bits under this schedule too.

## Offline replay

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_jumps.py
~~~

The replay checks 6,560 actual binomial residues modulo prime powers against the local formula. It checks 4,460 separation bounds and exercises 126 single-probe and five paired misses. All eight grid choices on each of 44 small rough inputs matched complete primality decisions, including 36 primes. The large schedule uses small integers for endpoints and analytic probability bounds. [Code and controls](proth_eta_jumps.py)
