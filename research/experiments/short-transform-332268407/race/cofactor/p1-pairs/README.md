# Stage two on the 11 archived Mersenne parents

`plan.py` searches the two intervals selected in `../yields.json`. It checks
5,107 and 14,588 primes respectively, independently by sieving and trial
division. The 199 schedules include wheels 30, 60, 90, 120, 140, 150, 180,
210, 330, 390 and 420. All selected schedules use wheel 210. The counts
below include the joint addition chain for all initial powers.

| \(B_1,B_2\) | Baby slots | Differences | Giant update products | Setup squares + products | Total operations | Stage two per parent | 11 parents, overlapped |
|---|---:|---:|---:|---:|---:|---:|---:|
| 7,500, 60,000 | Reference 24 | 4,000 | 499 | 9 + 52 | 4,559 | 97.05 s | 55.50 min |
| | 24 | 3,882 | 511 | 10 + 75 | 4,477 | 95.30 s | 55.18 min |
| | 48 | 3,410 | 507 | 14 + 113 | 4,043 | 86.04 s | 53.48 min |
| | 96 | 2,924 | 499 | 14 + 182 | 3,618 | 76.99 s | 51.82 min |
| 15,000, 180,000 | Reference 24 | 11,767 | 1,571 | 12 + 54 | 13,403 | 285.37 s | 123.96 min |
| | 24 | 11,360 | 1,615 | 7 + 99 | 13,080 | 278.51 s | 122.70 min |
| | 48 | 10,041 | 1,615 | 14 + 139 | 11,808 | 251.39 s | 117.73 min |
| | 96 | 8,601 | 1,587 | 16 + 217 | 10,420 | 221.83 s | 112.31 min |

The first difference initializes the accumulator by assignment. For the
reference, charging an extra multiplication here and an extra ratio update
at the last giant, then dropping setup, reproduces the earlier 4,500 and
13,339 operation counts exactly. With setup, the 24-slot savings in stage
two are 1.80% and 2.40%. At equal 96-slot capacity the best uniform scales
tested cost 80.71 and 231.35 seconds per parent.

These are projections using `../yields.json` at 17.06 ms per square, 21.30 ms
per product and 233.944 s per GCD. The overlapped model serializes GPU jobs
and uses one CPU GCD worker as soon as a parent is ready. It counts stage one
as \(\lfloor\log_2 E\rfloor\) squares for \(E=2p\,\mathrm{lcm}(1,\dots,B_1)\).
Actual memory throughput, transform precision, initialization beyond modular
arithmetic, checkpoints and recovery are unmeasured. The earlier 128 MiB
per transformed baby layout would require 3, 6 or 12 GiB for 24, 48 or 96
cached spectra alone. Setup peaks at 28–29, 52 or 100 logical residues for
these schedules, counting the output before releasing its inputs. The
24-slot comparison is the same-capacity result.

## Independent shifts and scaled orders

Let \(x=3^E\) modulo the Mersenne parent. If \(x^r=1\) modulo a factor, any
pair \(k,b\) with \(r\mid kD-b\) or \(r\mid kD+b\) detects that factor
through the difference
\[
 x^{(kD)^2-h}-x^{b^2-h}.
\]
The common shift \(h\) keeps the powers nonnegative, and the exponent
difference is \((kD-b)(kD+b)\). The unit \(x\) also makes every stage-one
hit appear in the final product.

For each pair of residue classes \(a,-a\bmod D\), choose signed offsets
\(s=a+jD\) separately. An edge from \(p\equiv a\) to \(q=p-2s\) uses
\(b=|s|\) and \(k=(p+q)/(2D)\). The two classes form a bipartite graph.
Within each class the planner greedily adds the offset yielding the largest
new maximum matching, using augmenting paths. Dynamic programming assigns
the finite slots to these class-specific choices. The offset search is a
heuristic. The largest search tries 32 signed offsets per class and retains
up to six at a time.

A second pass allows endpoints that are small multiples of target primes.
Short augmenting paths can then replace singleton differences with pairs.
Every endpoint is below the square of the least target prime, so at most one
distinct target prime divides it. At the longer bounds the 24-slot plan uses
35 orders exclusively through multiples of 11 and saves 22 extra products.
For example \(786\cdot210+611=11\cdot15061\). The audit regenerates all
eligible multiples independently, including both signs, and checks each
required prime against the exact exponent difference.

## Cost and reproducibility

A common addition chain builds the baby powers, the first giant and the
first two finite differences in the exponent. With
\(G_k=x^{(kD)^2-h}\), \(R_k=x^{(2k+1)D^2}\) and \(C=x^{2D^2}\), the updates
are \(G_{k+1}=G_k R_k\) and \(R_{k+1}=R_k C\). The final ratio is unused.
The reference receives the same setup optimization.

The alternative trace \(T_n=x^n+x^{-n}\) permits the single update
\(T_{(k+1)D}=T_D T_{kD}-T_{(k-1)D}\). Its setup uses memoized doubling and
odd-index products from \(T_0=2\) and \(T_1=x+x^{-1}\). The inversion would
have to cost below 4.23, 2.74 or 0.67 seconds at the short bounds and 15.06,
13.32 or 10.13 seconds at the long bounds to beat the corresponding
24-, 48- or 96-slot power schedule. These are crossover estimates.

Run `python3 -B plan.py` here to regenerate the matching, verify every
selected schedule and compare with `plans.json`. The `--record` option
refreshes the JSON. Each schedule has a SHA-256 fingerprint of its sorted
center-offset list. Both power and trace products are replayed on the seven
published divisors in `../yields.json`, detecting the five expected at the
short bounds and all seven at the long bounds. The 11 target parents enter
only the timing model.
