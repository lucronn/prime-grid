# A much shorter wheel suffix for the relaxed block test

## Protocol · December 20, 2026

The [high wheel](prime_norm_window_wheel_highfilter.md)
uses over 48 million high bits per rank to store a complete
period. Test whether a deterministic interval estimate
lets us reserve only **1,856 bits** and retain all remaining
bits as one affine test. More affine bits can reduce the
number of [coarse congruence classes](prime_norm_window_wheel_liftrelax.md).
Use \(v=110730941\) and the 13-panel reference, with
\(n=110730916\) high bits and 483,584 ranks per panel.

1. Fix an arbitrary common and panel prefix, rank and
   direct low part. For the remaining \(m\) bits, every
   small prime excludes a single residue. Use alternating
   inclusion-exclusion on the exact intersection counts.
   Compare cutoffs \(k=24,32,\ldots,80\), even upper
   order \(k\), odd lower order \(k+1\). Bound every
   rounding error and the omitted symmetric sums using
   \(P/\varphi(P)\). Test \(m=1856\) with order 64
   and the smallest sufficient \(m\) on the grid for
   relative errors \(2^{-64},2^{-120},2^{-160}\).
   Keep \(m=1856\) for the primary result.
2. Use pairwise-independent affine rank words as before,
   one pair of seeds for the direct low part, one fresh
   pair for each rejection round of the suffix. At each
   rank select its first passing suffix. Use 1,024 rounds
   and charge exhaustion anywhere. Compare 256 and 512.
   Debit false marks and all previous costs. Test the
   integer crossing at 13 panels and the predecessor,
   and the highest allowance over 1 through 512 panels.
   Charge every proposal read and small-prime test required
   by actual surviving coordinates. Include a strategy
   to reject nonmembers before sieving predecessors.
3. Check miniature upper and lower counts for every
   shift with wheel factors up to 13. Include incomplete
   periods, fixed low words, several suffix sizes and
   intersections exceeding the interval. Require failures
   from omitting endpoint rounding and imposing one
   residue on multiple ranks. Check finite first-pass
   distributions, joint independence, exhaustion,
   repeats, a failed earlier proposal and late matches.
   Count high comparisons and downstream checks in
   expectation and at an explicit tail. Compare bisection
   with a separate calculation. Use a low-priority M4
   thread below two CPU seconds, no physical labels,
   accelerator or cloud.

### Controls before the first grid

On complete small spaces test that the first admissible
suffix is uniform given any success, including two ranks
with different passing sets. Form product laws for three
rounds from direct counts of affine word pairs rather than
enumerating long sequences. For the cost cap verify
the number of high tests by conditioning on the sites
modulo \(V^2\), with the exact rank known before any high
bits. Compare the relaxed count under \(p=10b+136\).
Also check the older [five-variable count](prime_norm_window_blocks.md)
on its own population before interpreting the exponent.
Keep 9,400 extra setup seconds and two \(2^{-32}\)
work debits in the high-wheel calendar. Price the high
trial-list intersection under the same high-test cap.

## Result

A 1,856-bit suffix leaves **110,729,060 directly testable
bits**, up from 62,327,716. Suffix filtering preserves the
13-panel crossing at 483,584 ranks. On the
[relaxed seven-variable bound](prime_norm_window_wheel_liftrelax.md)
the initial class exponent falls from 104,498,183 to
99,658,049. The older [five-variable study](prime_norm_window_blocks.md)
on a different population already reached 99,657,852.
Both scales preclude literal traversal.

### Uniform bound on each short interval

Fix every bit except the \(m\) most significant free bits
of one rank. The label step is \(72 V^2 2^{n-m}\) and is a
unit at every wheel prime. For a product of \(j\) distinct
wheel primes their intersection is one class, whose fraction
in this interval differs from its reciprocal by at most
\(2^{-m}\). This works even for products exceeding the
length. Put \(G=P/\varphi(P)\), so the ideal passing
fraction is \(1/G\). From the [wheel interval](prime_norm_window_wheel_highfilter.md),
\(\sum_{p\mid P}1/p\le\log G<2.34\).

Use the degree \(k\) upper and degree \(k+1\) lower
Bonferroni bounds, \(k\) even. In the independent product,
the endpoints differ by the elementary symmetric term
of degree \(k+1\), at most \(2.34^{k+1}/(k+1)!\).
The number of terms in either expansion is at most
\((k+2)2^{25(k+1)}\). The relative error of the actual
passing fraction from \(1/G\) is therefore at most
\[
 \epsilon=G_{\rm hi}\left(
   \frac{2.34^{k+1}}{(k+1)!}+(k+2)2^{25(k+1)-m}\right).
\]
For \(k=64,m=1856\) this is less than \(2^{-218.71}\).
On the registered order grid, relative targets \(2^{-64}\),
\(2^{-120}\) and \(2^{-160}\) first fit in 898, 1,355
and 1,595 bits at orders 32, 48 and 56. No inclusion-exclusion
sum is evaluated during selection.

### Two types of affine seeds

Keep the [exact low geometry](prime_norm_window_wheel_shortgate.md)
through \(V^2\) with \(K=1919\). For each panel use the
[affine selection](prime_norm_window_wheel_highfilter.md)
with a pair of \(n-m+18\)-bit seeds, dropping the first
18 bits. These give independent uniform direct words for
each **pair** of ranks. For each of 1,024 rounds use
another independent pair of \(m+18\)-bit seeds for
the high suffixes. Use the first passing suffix per
rank. For any two ranks the entire two input streams are
independent conditional on the panel prefix, since each
pair of outputs is independent and the rounds use fresh
seeds. For analysis extend each stream indefinitely.
Charge any exhaustion of the actual finite streams by
a union bound, preserving pairwise independence in the
extended experiment.

At a fixed direct word the first passing value is exactly
uniform on its passing suffixes. Relative to the original
uniform high word, all retained outcomes have weight
between \(G/(1+\epsilon)\) and \(G/(1-\epsilon)\).
Every prime passes, and every high-word choice with a
passing suffix is attainable. This preserves the
\(2^{w-27}\) lower bound on available primes per rank
under Dirichlet GRH. All labels have 100,000,000 through
100,000,006 digits. Use the old conservative
\(1\pm2^{-120}\) multipliers on \(G\) and retain the
old \(2^{-240}\) margin. Apply the same conditional
Brun–Titchmarsh cap with \(n=110730916\), proportional
pair penalty, .002002 execution cost, two \(2^{-32}\)
work tails, guard, Hamming and all false-mark costs.
For \(j\) trials per rank add
\[
  gH(1-(1-2^{-160})/G_{\rm hi})^j .
\]
At the 13-panel design the binary logs of this charge
are −15.182, −52.948 and −128.479 for 256, 512 and
1,024 trials. The corresponding worst registered grid
values are −9.766, −47.532 and −123.063.

### Actual membership and work

For each original modular site derive its unique rank
and high value, subtracting the complete panel offset.
Check the direct word first. On agreement generate the
suffix proposals for this rank until the desired value
first occurs. If absent, reject without any wheel check.
If present, require that the exact label passes and all
earlier proposals failed. A repeated proposal needs
only its first occurrence. This is membership in the
selected set, so the old parity response and proof
schedule still apply. At nomination the original label
must also be reconstructed.

The expected number of modular points before the high
gate is \(gW^2/2=g2^{n+23}\). Given the low data,
each point has at most one possible rank. The mean number
of full trial lists inspected is at most \(g2^{m+23}\).
Using the existing second Markov debit, cap lists at
\(g2^{1911}\) with 1,024 proposal comparisons and up to
1,024 wheel tests each. This already covers rank-specific
generation for every match before a final proof request.
For an idea of the looseness, the **expected** number
of sites matching at least one proposal before predecessor
checks is at most \(g2^{23}\cdot1024\), or 111,669,149,696
at 13 panels. The cap on all lists is still much larger.
For the relaxed reader use the first Markov debit for its
relaxed output cap and handle thin classes by exact
individual rank selection including every rejection trial.
Only true spatial sites can request lists from the second
cap. No conditional probability is taken after observing
a match.

The bit count of the draw is
\[
  s+g(K+2(n-m+18)+2048(m+18)).
\]
The 13-panel tape is 379,950,419 bytes. Using 1 GB/s for
generation, 320 GB/s for transfers, the high-wheel schedule
including its extra 9,400 seconds, 75 days reserve and
4,999,095.757407 seconds for one proof and independent
replay, the remaining time on a T4 with one M4 thread is
19,940,446.236953 seconds, 3.171900807 seconds per raw
position. The probability floor crosses from .499999954590
to .500000514086. The best per-rank allowance is at 63
panels by 85,008 positions, .499996685100 to .500000646578.
Tape is 1,788,063,088 bytes and the price 3.635667141 s.
This budget must cover generation, all low-class work,
selection, membership, every rejected proposal, transfers
and retries.

Using \(p=10b+136\le n-m\) in the relaxed reader gives
\(b=11072892\) and \(U=2^{99658049}\). The coefficient
ring uses 132,874,840 bits per residue. There are 186
bits of initial class exponent left to gain if all \(n\)
bits could be imposed in the same way. The elapsed time
of an actual full-width feasibility call is unknown.
The direct search estimate is unaffected.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_smallsuffix.py
~~~

The [replay](prime_norm_window_wheel_smallsuffix.py)
checked 840 endpoints with 1,680 long-period terms.
Omitting endpoint rounding reversed 225 comparisons.
Freezing a residue changed 6,881 decisions. The 18
stream marginals and 399 pair probabilities passed
exact checks. Among the three-round membership cases
120 matched late, 102 had a repeated chosen suffix,
64 site comparisons had exhausted streams and 510 were
vetoed by an earlier passing proposal. A separate
quadratic inversion and log-probability implementation
reproduced both thresholds, all three minimum bit lengths,
tape and prices. One M4 run took .12 CPU and .14 wall
seconds, peak RSS 22,331,392 bytes. No fitting, production
draws, accelerator or cloud.
