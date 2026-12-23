# A public survivor list for 22 interval-existence answers

## Protocol · 2026-12-19

Use the [fixed wheel and three independent rows](prime_norm_prefix.md)
through \(Y=2^{25}\). Ask for the existence of an ideal of
norm equal to a label in a contiguous interval in the maximal
real subfield of \(\mathbb Q(\zeta_{2^{44}})\). Only for the
row chosen for descent, sieve the candidates through \(2^{32}\)
and use the surviving indices as public data. Test whether 22
such answers suffice with a net floor above .502, including
execution, overflow and composite marks. This changes both
the binary predicate and the information used for the final
proposal. Compare the 22-bit hidden-output ceiling. Price
the added work separately from the unknown query evaluator.

Preliminary estimates used unconditional survivor variance
and screening through \(2^{34}\). Test a lower cutoff by
conditioning on one actual prime and using the 8,192nd
factorial moment of the number of *other* survivors.
Verify the tail constants, exact combinatorial inequality,
finite slope endpoints and behavior at a zero slope residue.

Before the reduced replay, use toy starts \(127+480a\)
with \(0\le a<16\) and slope \(480\Delta\) with
\(9\le\Delta<25\). Use width six and sieve at 7, 11, 13
and 17. Compare every two companion positions at a prime
label to the forbidden slope residues, both inclusion and
exclusion truncations and every nonempty clipped slope
interval. Drop clipping in a control. Check the survivor
descent at capacity four on every pair of nested masks
of width six, including overflow, empty sets, root tests
and skipped composites. Check small prime-power blocks
independently by the rolling residues modulo \(2^t\)
and by the block criterion. Compare a batched remainder
tree and linear strikes with direct remainders on the same
small rows. No production sieve or full-size integer.

## The schedule

Use the [same definitions](prime_norm_prefix.md) with
\(X=2^{332192840},\ k=166096420,\ K=2^{k+400},\,
J=2^{k+368},\ L=2^{21}\). Each row has
\(N_i=A_0+m(a+i\Delta)\), with independent uniform
\(0\le a<K\) and \(\Delta\) on \(J\) consecutive values.
The odd wheel in \(m\) is the product through \(Y\).
Only the row lengths and the corresponding starting slopes
change. Use the following sizes.

| Row | Physical width \(n\) | Capacity \(M\) | Root tests before descent | Bisections |
|---|---:|---:|---:|---:|
| First | 2,671,771 | 2,097,152 | 1 | 21 |
| Second | 1,335,885 | 1,048,576 | 2 | 20 |
| Last | 1,335,885 | 1,048,576 | 2 | 20 |

Test the first full row, then the second if the first is
empty. Choose the first positive row or, if both are empty,
the last untested one. Sieve just this row by every prime
\(Y<p\le2^{32}\). Abort on zero survivors or overflow.
Bisect the ordered survivor list, rounding the two lengths
to differ by at most one. Ask whether any label between
the first and last survivor of the left part, endpoints
included, has the required ideal. Keep the left part on
yes, otherwise the right. At one survivor attempt the same
deterministic proof as in the original schedule.

Whenever no composite has a positive answer, every deleted
slot contributes zero, and every prime survives. Thus the
interval test gives the correct existence answer on the
selected sublist, even for multiple primes. A root answer
on the final row is unnecessary. The public list depends on
the actual input. The previous .484067 upper for 22 bits
assumes a fixed menu of outputs determined by independent
coins and the replies on three equal independent rows.

## Composite answers

Let \(Q=2^{44}\). For odd \(p\), the residue degree in the
maximal real cyclotomic subfield is the order of \(p\) in
\((\mathbb Z/Q)^\times/\{\pm1\}\), by the cyclotomic
Frobenius and passage to the quotient by conjugation. The
ideal norm condition is precisely \(p^e=\pm1\bmod Q\)
for each \(p^e\Vert N\), since exponents of prime norms
are nonnegative multiples of this residue degree. Every
prime label passes, as \(N=-1\bmod Q\). Only ideal
existence is requested. Requiring a principal ideal would
need another argument.

A composite with at least two distinct prime blocks has
one \(r=p^e\le T=2^k\). For a pure power the exponent is
odd since \(N=7\bmod8\). The order above is a power of
two so \(p\) itself is split, and use \(r=p\le T\).
At fixed slope each such possible \(r\) has divisibility
probability at most \(1/r+1/K\). All are off the wheel
and the rounding terms together cost at most \(T/K\).

For the split primes the reciprocal sum through \(4Q\)
is at most \(2(1+1/2+1/3+1/4)/(Q-1)<4.17/Q\).
Beyond \(4Q\), the Brun–Titchmarsh bound on the two
classes is \(8x/(Q\log(x/Q))\). Partial summation gives
\[
 \sum_{\substack{p\le T\\p=\pm1\bmod Q}}\frac1p
 \le\frac{4.17+8/\log(T/Q)+8\log(\log(T/Q)/\log4)}Q
 <\frac{151}{Q}.
\]
For \(e=2\), minus one is impossible and \(p=\pm1\bmod Q/2\),
so even summing over all integers from \(Q/2-1\) costs
at most \(1/(Q/2-2)\). For \(e\ge3\) sum
\(1/(p^2(p-1))\) over all integers \(p>Y\), at most
\(Y^{-2}\). With rounding included the sum is below
\(154/Q\) per slot. The debit for all 5,343,541 slot
occurrences is below .00004678. These bounds are uniform
over fixed wheel origins and need no GRH.

## Prime-bearing rows that overflow

Use \(u=.28062076,\ v=.281715,\ c=.07936333\) from the
[progression proof](prime_norm_prefix.md), assuming Dirichlet
GRH. Singles have probability between \(u/L\) and \(v/L\),
pairs at most \(c/L^2\). In particular, any one row has
a prime with probability at least
\[
                    p_n=nu/L-\binom n2 c/L^2 .
\]
The original slope and label bounds hold since each width
is below \(2L\). Use the full three-row union before
charging any pre-sieve failure.

Fix slot \(i\) and a set of \(h=8192\) distinct other slots.
Freeze \(z=a+i\Delta\) at a prime first label. The possible
slopes form an interval of length \(T_z\). At each sieve
prime \(p\), companion \(j\) is hit when
\[
         \Delta=-N_i/(m(j-i))\bmod p .
\]
These \(h\) residues are distinct, as \(p>n\) and \(N_i\)
is a prime greater than \(p\). In particular the slope zero
modulo \(p\) hits none of the companions. For each subset
of \(j\) sieve primes the simultaneous strike count is
\(T_z\prod_{p} (h/p)\) up to additive error \(h^j\),
by CRT over just those primes.

Define \(\sigma=\prod_{Y<p\le2^{32}}(1-1/p)\).
The [two-sided Mertens estimate](quadratic_line_radius_strip_square_budget.md)
gives \(\sigma<.783348\) and \(\sum 1/p<.251\) on this band.
Truncate inclusion and exclusion after the even term
\(b=32768\). For independent uniform residues the excess
of this upper bound over the exact product is at most
\[
       \frac{(.251h)^{b+1}}{(b+1)!}<2^{-65536}.
\]
Also \(\prod_p(1-h/p)\le \sigma^h\).
The sum of absolute CRT rounding errors is at most
\((b+1)(2^{32}h)^b<2^{1474576}\).
There are fewer than \(2K\) possible \(z\), because
\(nJ<K\). Sum \(T_z\) over prime first labels, returning
to the actual first-prime probability. On division by
\(KJ\) the joint probability of that prime and survival
of all \(h\) companions is at most
\[
     \frac vL(\sigma^h+2^{-65536})+
                    2^{1474577}/J .
\]

If the row overflows and \(i\) is prime, at least \(M\)
other slots survive. Sum over the companion sets, divide
by \(\binom Mh\), then sum over \(i\). The ratio of the
two binomial coefficients is below \(2^h\). Both tiny
error terms together then contribute less than \(2^{-100}\)
per row. The resulting upper bound on the loss is
\[
 B_n=\frac{nv}{L}
 \left(\frac{n(.783348)}M\right)^h
 \exp\left(\frac{(1/M-1/n)h(h-1)}{2(1-h/M)}\right)+2^{-100}.
\]
Indeed, replace \(n-1\) by \(n\) in the numerator and
bound \(\log((1-j/n)/(1-j/M))\) by
\(j(1/M-1/n)/(1-h/M)\).
This needs no individual estimate conditional on a short
clipped interval. It charges overflow on a row with at
least one prime. An empty-of-primes earlier row can only
interfere through an already charged false answer.

The independent-row union exceeds .50436108 and
\(\sum B_n<.00002532\). Therefore the probability after
the composite, overflow, execution and proof-distance
debits is at least
\[
 .50436108-.00004678-.00002532-.002002-2^{-60}
                     >\mathbf{.50228}.
\]
This is conditional on the specified acquisition, calendar
and zero prior exclusions. It gives no measured improvement
to the direct search.

## Sieve cost and replay

Stream odd integers in segments of \(2^{20}\), striking
with the base primes through 65,535 and using widened
arithmetic at segment boundaries. The
[prime-count bound](prime_near_full.md) gives fewer than
244 million primes. In batches of up to \(2^{20}\) primes
build a binary product tree. Reduce the single chosen
\(A,s\) at its root and then down the tree. For
\(s\ne0\bmod p\), clear the index \(-A/s\bmod p\)
if in range. For zero step clear all if \(p\mid A\),
otherwise clear none. A whole-row clear ends the search.
Every other prime clears at most one index.

There are at most 233 batches, hence at most 466 reductions
of a full input by a root product. Below them a batch of
\(b\) leaves uses \(b-1\) products and \(4(b-1)\)
remainder steps for the two inputs. A packed tree with
32 bits per leaf per level takes at most 84 MiB for
21 levels, omitting arithmetic at padding nodes and
passing through sole children in the last batch. Two levels
of remainders for both inputs take 16 MiB. Allow 84 MB
for the two full inputs and 16 MiB for the segment, base
sieve, bitmap and 32-bit survivor list. These are data
sizes before large-integer scratch and query workspace.
The three independent random draws still use 124,572,603
packed bytes in total.

Use the [earlier generation and strike assumptions](quadratic_line_radius_strip_singular_grid_cmbulk.md)
of 10 ns per odd and 50 ns per strike, plus the
[raw slot allowance](prime_near_depth.md) of 1 ms each.
Let \(t\) include all tree work, inverse handling and
remaining sieve overhead, amortized over the prime-count
cap. The old short-input root benchmark does not measure
this new cost. Against the [same one-year budget](prime_norm_prefix.md)
of 16,205,116–17,728,234 seconds after proof, independent
replay, setup and reserve, use
\[
 T_{\rm sieve}=2^{31}10^{-8}+244000000(t+50\cdot10^{-9})
                        +2671771\cdot10^{-3}\quad\text{seconds}.
\]

| Assumed \(t\) | Charged sieve seconds | Hours left per reply including all other work |
|---:|---:|---:|
| 100 µs | 27,106 | 204.26–223.49 |
| 1 ms | 246,706 | 201.49–220.72 |

These sensitivity points are unmeasured. An explicit list
of all embeddings of the degree-\(2^{42}\) field would
already have over four trillion entries. The open question
is how to determine interval support in the time available.

Run `python3 -B prime_norm_public_sieve.py`. The
[replay](prime_norm_public_sieve.py) passed 256 rows,
including eight zero-step all-hit and 88 zero-step no-hit
cases, 1,170 companion checks (dropping clipping changed
1,088), 1,458 mask cases with 506 aborts, 2,614 factorial
inequalities and 26,880 small prime powers. For the
exponential in \(B_n\), write \(x=n(.783348)/M-1<0\)
and bound \(\log(1+x)\le x-x^2/2\). Bound the resulting
negative exponential by the reciprocal of the degree-70
positive Taylor sum. The rational floor is .50228700294.
The single M4 run cost .08 CPU seconds, .10 wall seconds,
16,826,368 bytes peak RSS. The replay tested arithmetic
identities and constants without estimating prime rates.

