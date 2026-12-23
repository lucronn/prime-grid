# Auditing a fast Mersenne screen after the checkpoints have been saved

Three random product comparisons and a terminal check give
a conditional probability at most **\(2^{-66}\) of discarding
a prime per attempt**, for any number of wrong transitions
in a fixed checkpoint sequence. The checks require exact
verification arithmetic, the true starting value, an immutable
sequence and fresh independent random draws after that sequence
is fixed. This allows the [10M triple-check trial](mersenne_crossover_t4.md)
to be considered across a larger range than the
[two-plane coefficient certificate](mersenne_lane_correction.md#two-plane-range-certificate)
alone. The [CPU prototype](mersenne_checkpoint_audit.py)
and [offline pricing](mersenne_checkpoint_price.py) use the
existing power-10 schedule. The audit adds work. The potential
time saving comes from using the shorter transform on the
main trajectory. No timing of the combined device implementation
is available.

## Decision and bound

Set \(M=2^p-1\) for odd \(p\ge5\), \(t_0=0\),
\(t_n=p\), \(b_i=t_i-t_{i-1}>0\). Let \(X_0=3\)
and \(Y=X_n\). On a prime modulus Fermat gives
\(3^{2^p}=3^{M+1}=9\bmod M\).
Use the following extra condition before accepting a negative
screen. Retain the standard PRP proof and its independent
replay. Route a possible hit to deterministic Lucas–Lehmer
testing and independent confirmation.

1. Take all the raw points \(X_i\) at the expected indices.
   Require canonical values in \([1,M-1]\). Incomplete,
   invalid or zero samples require trusted recovery.
2. With \(K=2^{22}\), use
   \(G=\gcd(M-1,\operatorname{lcm}(1,\ldots,K))\).
   If \(Y^G=9^G\bmod M\), route to trusted recovery,
   including the hit path when \(Y=9\). Compute \(G\) by
   multiplying \(\gcd(q,2^p-2)\) over the largest powers
   \(q\le K\) of each prime. These powers are coprime, and
   each GCD uses one small modular power. For tiny controls
   one can truncate \(K\) to \(2^p\) since \(M-1<2^p\).
3. Draw three independent vectors with all entries uniform
   on \(1,\ldots,K\). Each draw uses three random bytes per
   weight, takes the low 22 bits and adds one. With
   \(m=\min_i b_i\), require every row to satisfy
   \[
     \prod_i X_i^{a_i} =
     \left(\prod_i X_{i-1}^{a_i 2^{b_i-m}}\right)^{2^m}
     \pmod M .
   \]
   After any failed, lost or interrupted audit, use trusted
   recovery. A production caller must persist this decision
   through restarts. The CPU reference is stateless.

**Proof.** Assume \(M\) prime. All samples are units.
For analysis set \(e_i=X_i/X_{i-1}^{2^{b_i}}\).
Then
\[
  Y/9=\prod_i e_i^{2^{p-t_i}},\qquad
  \text{passing a row}\ \Longleftrightarrow\ \prod_i e_i^{a_i}=1.
\]
If all errors have order at most \(K\), every order divides
both \(M-1\) and the LCM. The terminal test routes this
case to recovery. Otherwise, whenever the terminal test
permits a negative, some \(e_j\) has order greater than
\(K\). Fix all other entries of one row. At most one of
the \(K\) consecutive powers of this \(e_j\) can attain
the required value. The three rows give \(K^{-3}=2^{-66}\).
With only one nonidentity error, every positive exponent
in the specified interval catches it. The proof places no
distributional assumptions on the earlier arithmetic or
on the number, signs or locations of faults.

The guarantee concerns loss of a prime. A passing row on a
composite need not establish its true residue. Hardware faults
during verification, a changing transcript, wrong point
indices, a biased sampler or an erroneous final decision
fall outside the proof. Retrying until success can destroy
the bound. With at most one attempt per archived candidate,
even a union bound over 788,011 attempted screens gives
\(1.068\cdot10^{-14}\). This is a probability budget under
the stated assumptions. It supplies no measured fault rate.

**Sharp case.** On a hypothetical Mersenne prime with
\(p>K\), two adjacent errors \(2,2^{-1}\) leave terminal
ratio \(2^{(2^{b_{i+1}}-1)2^{p-t_{i+1}}}\). Choose
\(2^{b_{i+1}}\ne1\bmod p\). The ratio has order \(p\)
since 2 has order \(p\) modulo \(2^p-1\).
Such a gap exists for the native schedule of power at least
two. Writing \(s_j=\lceil p/2^j\rceil\) and
\(S=\sum_{j=2}^k s_j\), the gap into the midpoint is
\(s_1-S\) and the last gap is \(s_1-S-1\). Both have a
predecessor. Two consecutive powers of two cannot both be
one modulo odd \(p\). A row now passes exactly when the
two weights agree. This attains \(2^{-66}\) with three
rows. The [proof point construction](mersenne_proof_power.md#a-proof-point-constraint)
must have positive, distinct gaps.

## Implementation and evidence

The [stock schedule](<../experiments/short-transform-332268407/race/checked-prpll/src/Proof.cpp#L146>)
at power 10 contains 1,024 raw points. The final compact
file has only 11 residues. The natural audit boundary is
after [background writes finish](<../experiments/short-transform-332268407/race/checked-prpll/src/Gpu.cpp#L3788>)
and before reducing proof power or removing raw points.
A device implementation can draw all weights after closing
the writer and stream the frozen files once, reusing the
terminal value from the gate. The CPU reference materializes
a tuple and serves as a small-input oracle.

Keep six accumulators and square each current point to
obtain all its required binary powers for both neighboring
transitions in every row. Supply 33 bits for shifted weights
when the gap difference reaches ten. Complete the three right
sides with \(m\) more squares each. The grouped formula avoids
division, even for composite moduli.

### Exhaustive checks

Use \(K=4\) and enumerate every nonzero sequence with the
given seed. The first schedule is synthetic. The second
is native. Count a passing row only on sequences which clear
the terminal gate.

| p | Gaps | Sequences | Gate routes | Eligible | Attain 1/4 | Passing individual rows |
|---|---|---:|---:|---:|---:|---:|
| 5 | 1, 2, 2 | 27,000 | 5,400 | 21,600 | 76 | 50,400 / 1,382,400 |
| 7 | 4, 3 | 15,876 | 756 | 15,120 | 84 | 2,280 / 241,920 |

The Python calculation used full product distributions and
compared 12,864 rows against direct modular calculations.
An independent JavaScript enumeration built every path from
its transition errors and tested all eligible rows directly.
It reproduced both tables. Every row detected all 312
eligible isolated errors. With the terminal gate removed,
negating the correct last point at 127 passed eight of 16
rows. With zero-based weights the two cases gave 120 and
324 sharp paths, including isolated errors. This motivated
the positive weights.

- Ten small prime trajectories and their final sign flips
  routed to trusted work. Seven composite trajectories
  passed the negative audit. All 102 malformed input controls
  routed to recovery.
- With the true spacings at 332,268,407, 371,326,717,
  389,151,821 and 408,944,629, reduce only the arithmetic
  modulus to 1,000,003. The three comparisons matched a
  separate product of the injected errors for every path.
  Clean paths passed. At each spacing all rows rejected the
  seeded paths with 1, 33 and 1,024 errors respectively.
- On exact GMP trajectories at 8,179, 8,191 and 9,689 the
  same saved points regenerated all six [native digest controls](mersenne_proof_power.py:104)
  at powers 7 and 10. Each proof passed the independent v2
  verifier, and the new comparisons all agreed. The gate
  routed 9,689 to primality confirmation in both geometries.

### Verifier width

The smaller arithmetic producing a record may be wrong.
The verifier requires reliable arithmetic throughout.
Take a stock two-field transform of length \(n\) and use
the [enlarged digit peak](mersenne_lane_correction.md#arithmetic-and-certified-input-range)
with slack \(T=2^{25}\). For raw input widths
\(w=\lfloor p/n\rfloor\ge31\), require
\(C_T(0)\le\lfloor Q/2\rfloor-8P_{31}\)
where \(Q=P_{31}P_{61}\).
The [extra margin](mersenne_table_carry.py) covers the
native lazy quotient and the redundant representation
of an M31 zero. For scale one,
\(n(1+T/2^{w-1})^2<T-6\) at \(n\le12\cdot2^{20}\).
The [carry induction](mersenne_lane_correction.md#carry-width)
with \(K_c=(T-4)2^w\) gives
\[
 |c_i|/2^{b_i^{\rm digit}} < (T-6)2^w,\qquad
 (T-6)2^w+K_c/2^w+2<K_c .
\]
The final neighbor carry changes the high digit by less
than \(T\). This requires the balanced loader, the specified
pair normalization and correct device operations. Every
archived exponent is coprime to its chosen size. The
calculation checks each floor width separately.

| Verifier | Archived rows | Total main advances | Last archived p | Last peak / Q |
|---|---:|---:|---:|---:|
| 11M | 506,748 | 193,555,477,180,062 | 394,733,663 | 0.49999803 |
| 12M | 281,263 | 113,023,073,687,007 | 408,944,629 | 0.04797931 |

The 11M inequality stops at 394,733,696 under this bound.
At 389,151,821 the peak is about \(0.25622Q\).
The upper group needs a separately priced verifier. The
latest [T4 sample](mersenne_lane_correction.md#integrated-t4-result)
with an extra M19 transform at 371,326,717 remains retired.

## Price at 389,151,821

Here \(G=2,097,150\) and the gaps are 380,025 through
380,032. For the streamed binary algorithm charge
\[
 S=3m+22+\sum_i(22+b_i-m)+2(\operatorname{bits}(G)-1),\qquad
 P=2\cdot3\cdot22n+2(\operatorname{popcount}(G)-1),
\]
where \(n=1024\) is the number of gaps here. This gives at
most 1,168,886 squares and 135,206 products. Price a product
at two stock squares, a further read of 49,811,439,616 bytes
at one second per point, and setup at five seconds.
Keep the original triple comparisons, terminal GCD, native
proof and independent serial replay. Each calibration uses
its own stock step price. The reported speed ratio divides
stock time by the new time.

| Archived T4 calibration | Extra audit seconds | Stock days | Audited days | Saved | Ratio |
|---|---:|---:|---:|---:|---:|
| [6,272 steps](mersenne_direct_checks.md#direct-run-evidence) | 12,751.88 | 40.48616 | 38.89860 | 3.921% | 1.0408× |
| [49,280 steps](mersenne_crossover_t4.md#measurements) | 13,622.99 | 43.24039 | 40.48687 | 6.368% | 1.0680× |

The fresh audit consumes roughly 0.15–0.16 days per
negative at these assumed rates. The two historical
trials share their first 6,272 steps. The three short-run
slices range from a **1.824% loss** to an 8.578% saving.
The two longer halves project 4.496% and 8.163% saved.
A later [11M control](LEDGER.md:66107) projected 39.0377
days on its own. At five times the audit arithmetic cost,
the paired estimates fall to 2.581% and 5.020% saved.
At a 5% probability of adding one full stock run to a
fully charged attempt, the two estimates give a 1.079%
loss and 1.368% saving. Additional span retries consume
further time.

A competing [stock hybrid](<../experiments/short-transform-332268407/race/checked-prpll/src/fftbpw.h#L196>)
at 8M covers this range. The [available comparison](<../experiments/short-transform-332268407/race/broad-screen/cuda/summary.json>)
at 337,223,773 measured 7.547 ms on a 7M hybrid and
6.690 ms on a 9M two-field plan. A matched 8M timing and
a device implementation of the audit are missing. The
rejection rate, actual I/O cost and full-width cost of
both verifiers remain open. The base-3 probable-prime
screen retains the requirement of an independently
verified deterministic proof on any hit. No improvement
is credited to the [overall 50% estimate](prime_norm_window_queueprice.md).

## Reproduction

One low-priority M4 thread ran the final controls with
proofs in 9.34 s wall and 9.30 s CPU, peak RSS 43,237,376
bytes. The final price replay used 1.61 s wall and
1.54 s CPU, peak RSS 110,297,088 bytes. A preliminary
large-LCM timing was stopped after about 25 seconds.
The factorwise GCD calculation replaced it. All runs
here were local, using previously saved T4 records.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with gmpy2==2.3.2 --python 3.12 python -B -u mersenne_checkpoint_audit.py --proofs
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_checkpoint_price.py
~~~
