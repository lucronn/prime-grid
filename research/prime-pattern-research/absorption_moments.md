# What the weighted absorption curve determines

## Protocol · 2026-12-18

Continue the [weighted walk](<../experiments/short-transform-332268407/race/common-power/folded-lucas/proth_cm58renew.md>)
on the [current mask](<../experiments/short-transform-332268407/race/common-power/folded-lucas/proth_cm58lowpart.md>).
Write \(N_i=1+L_i,\ L_i=29(3073+6i)^2 2^M\),
\(M=332192807,\ 0\le i<2^{26}\). Use the actual
integer weights
\[
 w_i=1+2^{27}\sum_{j=1}^4 2^{29(j-1)}
             (i^j\bmod67108879).
\]
For \(D_i=L_i-\varphi(N_i)\) let \(f_i=D_i/L_i\).
The curve and the moments at zero are
\[
 A(R)=\sum_i\frac{w_i}{1+Rf_i},\qquad
 m_j=\sum_i w_i f_i^j .
\]
For a prime \(f_i=0\). For each composite the earlier
proof gives \(v_2(D_i)\le M-51353\) and
\(f_i\ge1/(\sqrt{N_i}+1)\).

Test how much these promises alone yield. Require the
same labels and weights in each compared pair, even
unit counts and at most four zero rates. Hold any
known exclusions fixed. Use abstract masks of units
for obstructions, with no claim that a chosen count is
a totient. Separate access to the actual arithmetic
positions of units and exact rational samples.

* Try to force a collision at the first 5,250 positive
  moments on the full remaining set. Use the
  prime-researcher interval argument with 4,096 and
  1,048,576 variable bits, also 256 bits to approach
  the real transition. Check both zero-versus-one
  and one-versus-two counts. Quantify precision over
  the entire interval of positive odds before the
  transition. Use integer inequalities on bit lengths.
* Seek a small explicit witness with the prescribed
  weights using labels 0 through 90, including a zero
  at label zero. Search increasing shift products
  with coefficients in \(\{-1,0,1\}\) and degree at
  most 90. Test exact moment equality, a first
  differing term, the response at odd odds, and
  rounding. Keep these as reduced arithmetic cases.
* Compare the exact rational denominator to the
  143-bit answer. Test a family of consecutive odd
  denominator choices and bound cancellation using
  gcds. Check the bound independently on short
  integer sums. Include the cost of acquiring moments
  and recovering individual labels. Give no search
  credit for a reconstruction already using unit counts.
  No target powers, GPU, Colab or fresh search labels.

## Additional test · sparse high moments

The consecutive-moment collision suggests testing a
different choice of orders. Use three random primes
\(2^{61}<p<2^{64}\). Ask for the single weighted
moment of degree \(p-1\) modulo each \(p\). Test
whether subtracting each from the total weight gives
the packed answer by CRT. Require a uniform bound
on accidental zeros across all unresolved labels and
all three moduli. Include prime generation, candidate
supply, proof and replay and the actual remaining
cost of producing the moments. Check all 255
nonempty subsets of the existing eight-label
reduced control at exponent 295. Use three small
Proth certificates for the 64-bit field moduli,
direct unit counts on the five earlier tiny examples
and planted modular collisions. Test the precision
obstruction for every higher ordinary moment as
well as the absorption curve.

The three-prime subset checks passed. Try two by
shrinking the count field from 27 bits to three
while retaining all four 29-bit power sums.
Require exact recovery only when the count is at
most four. Test all eight-label subsets again,
including the overfull cases, and check the
converted code against the original decoder.

## Exact consecutive moments can lose the answer

The following is an information bound for the
specified size and valuation promises. The masks
need not arise from totients of the fixed integers.
It holds for **any** set of 13,876,596 remaining
labels with the prescribed weights, even if the
decoder knows their identities.

Keep two labels in reserve. Write \(n=13876594\),
\(H=2^b\). Number the other labels in any order
starting at zero. For each choose an integer \(t_i\)
in the disjoint interval \([iH,(i+1)H)\), using the
corresponding original weight \(w_i\). There are
\(2^{bn}\) assignments. Since \(t_i<2^{b+24}\) and
\(\sum w_i<2^{167}\), the first \(d\) positive
integer moments take fewer than
\[
 2^{167d+(b+24)d(d+1)/2}
\]
different vectors of values. Whenever the exponent
is less than \(bn\), two assignments have identical
weighted moments.

Drop their identical coordinates temporarily and
subtract the smaller of the two values at the first
remaining coordinate from every remaining value
on **both** sides. The binomial theorem preserves
all equalities since the weight sums also agree.
The intervals are disjoint and increasing. One
profile now has exactly one zero and the other
has none. Restore the unchanged coordinates with
common positive values. Use a reserved common zero
if each profile must contain at least one prime
label. This ingredient from prime-researcher review
avoids requiring equal weights at different positions.

Take \(A_0=166096400\) and divide each new value
by \(2^{A_0}\) to get \(f_i\). The corresponding
\(D_i\) are even integers. Each positive rate has
\[
 2^{-A_0}\le f_i<2^{b+24-A_0},\qquad
 v_2(D_i)< M-A_0+b+24\le M-51353 .
\]
These rates meet the real lower bound since
\(2A_0<M\). Even counts can be arranged in reflected
pairs. The two possible zero counts give different
packed answers. This construction establishes no
additional prime or composite labels.

| Variable bits \(b\) | Positive moments equal through | Spare counting bits | \(\log_2 R\) through | Absolute curve difference below |
| ---: | ---: | ---: | ---: | ---: |
| 256 | 5,036 | 280,572 | 166,096,000 | \(2^{-604273}\) |
| 4,096 | 5,252 | 4,814,580 | 166,092,160 | \(2^{-630193}\) |
| 1,048,576 | 5,267 | 3,143,239,755 | 165,047,680 | \(2^{-631993}\) |

For the last two columns require all changed rates
to satisfy \(Rf_i\le2^{-120}\). In the expansion of
\(1/(1+Rf_i)\) through degree \(d\) the signed
remainders have common sign and size at most
\((Rf_i)^{d+1}\). After the moments cancel, the
remaining difference is at most
\(2^{167-120(d+1)}\). This allows arbitrary real
queries in the stated interval with absolute-error
oracles whose tolerated errors mask this difference.
Exact rational evaluation has different information.

There is also a precision obstruction for the full
sequence of moments. At \(b=4096\) choose all
positive restored values equally small. Every
moment beyond order 5,252 is below
\(2^{167-166092280\cdot5253}\) in both profiles.
Round to nearest with 872,482,746,672 fractional
bits and both infinite lists agree. Alternatively
place a common positive rate \(2^{-51353}\) at the
second reserved label. After rescaling moment \(j\)
by \(2^{51353j}\), its contribution is an exact
integer of at most 143 bits. The remaining tail
is below \(2^{167-(166092280-51353)\cdot5253}\).
Thus even rounding to 872,212,989,363 binary
significant bits with unbounded exponents gives the
same two lists. Subtracting an identified anchor
before rounding or accessing modular residues can
supply extra information.

### An explicit small collision

On labels zero through 90, \(90^4<67108879\),
so the weight is a polynomial of degree four.
The product
\[
 \prod_{a\in\{1,2,3,5,7,9,11,12,13,15\}}(1-X^a)
   =\sum_i c_i X^i
\]
has degree 78 and 40 nonzero coefficients, all
\(\pm1\). The [shift search](absorption_moments.py)
checks its coefficients independently by expanding
all 1,024 subsets. At \(c_i=1\) assign the pair
\((i,i+1)\), and at \(-1\) reverse it. Only one
profile has a zero. For \(j\le6\),
\(w_i(i^j-(i+1)^j)\) has degree below ten.
The zero of order ten at 1 implies
\(\sum_i c_i i^t=0\) for \(t<10\), proving all
six weighted moment equalities. The seventh
difference before scaling is nonzero with 165 bits.
The small check divides by \(2^{192}\) and confirms
the distinct residues at odds 1, 3 and \(2^{343}-1\).
At the last value ordinary rounding also recovers
the two answers. This uses the raw weight formula,
with no assumption that these 40 labels survived.

## What exact rational access buys

At odd positive integer odds the 143-bit two-adic
residue already recovers the prime mass by the
[valuation argument](<../experiments/short-transform-332268407/race/common-power/folded-lucas/proth_cm58renew.md>).
Even \(m_1\) can give individual information. Write
\(s_i=3073+6i\). If \(p^v\parallel s_i\) with
\(p\nmid w_i\) and \(p\) divides no other selected
\(s_j\), then
\[
 29\cdot2^M s_i^2 m_1 \equiv w_iD_i\bmod p^{2v}.
\]
Other terms vanish in the ring of rationals with
denominators prime to \(p\). A nonzero result proves
a composite. The controls verified 35 private-prime
residues on 32 labels. The dyadic collision masks
can cancel their odd denominators, explaining why
these observations do not contradict the bound.

A literal reduced fraction for \(A(1)\) can be
large. Use \(n=13876596\) and \(f_i=(2i+1)/2^{A_0}\).
Write \(d_i=2^{A_0}+2i+1\). At each odd prime let
\(e_1\ge e_2\) be the two largest denominator
valuations. The reduced denominator of
\(\sum w_i2^{A_0}/d_i\) retains at least
\(e_1-e_2-v_p(w_{i_*})\) powers, with \(i_*\)
a maximizing label. This follows from the unique
term of lowest valuation whenever the bound is
positive. At each prime power the number of
multiples among the \(d_i\), less one if nonempty,
is at most \(\lfloor(n-1)/p^j\rfloor\), by their
spacing. Legendre's formula therefore bounds all
losses beyond the maximal valuations by \((n-1)!\).
Paying those losses twice covers \(e_2\) as well.
The reduced denominator is at least
\[
 \frac{\prod_i d_i}{((n-1)!)^2\prod_i w_i},
\]
over \(n(A_0-48-143)=2304849989424564\) bits,
about **288 decimal TB** in this abstract example.
The calculation matched 160 reduced rational sums.
A residue implementation need never materialize
that denominator.

## Two word-sized outputs can bypass the collision

Use independent external randomness to draw two
distinct primes \(2^{61}<p<2^{64}\) uniformly
without replacement. Compress the count field to
three bits, keeping the same four power sums:
\[
 u_i=1+8\sum_{j=1}^4 2^{29(j-1)}
       (i^j\bmod67108879).
\]
For each field ask for the one high moment
\[
 T_p=\sum_i u_i (D_i/L_i)^{p-1}\bmod p .
\]
No such \(p\) divides \(L_i\) since its only prime
divisors are 2, 29 or factors of \(3073+6i<2^{29}\).
Fermat's theorem gives
\(\sum_i u_i-T_p=\sum_{p\mid D_i}u_i\bmod p\).
The known denominator can also be omitted entirely
from this formula. Each actual prime contributes to
the latter sum. A composite can enter by an accidental
zero in either field.

If there are at most four primes and no accidental
zeros, each sum of four residues is below \(2^{29}\)
and the count is below eight. The packed integer is
below \(2^{119}\), within the product of the two
moduli. CRT gives its exact value. Recover the count
from the low three bits and put the payload above
a 27-bit count for the original Newton decoder.
For an arbitrary number of primes use the original
weights with three fields instead. Their product
exceeds \(2^{183}\) and the total weight is below
\(2^{167}\), recovering the old count even on
overfull blocks. A common order equal to the lcm of
the three \(p-1\) also works. This changes the
requested orders and precision from consecutive
ordinary moments.

### Risk and price

The base-two log of the product of primes in this
range exceeds \(2^{64}-65-64\cdot2^{32}-2^{62}\).
The first three terms follow from the central binomial
coefficient dividing the lcm up to \(2^{64}\), after
charging higher powers. The last term bounds the
log primorial through \(2^{61}\) by summing the
dyadic binomial coefficient bounds. Consequently
more than \(2^{57}+2\) primes are available.
Draw uniformly among the \(2^{63}\) odd words
below \(2^{64}\). Reject values outside the interval,
composites and repeats. Acceptance is at least
\(1/64\) per draw. With 8,192 attempts per field
the failure allowance is
\(2^{-128}\) each. This assumes exact primality
checks on the sampled words. The three fixed Proth
primes in the replay test identities only.

Each nonzero \(D_i<2^{332192870}\) can have at
most \(\lfloor332192870/61\rfloor\) different
prime divisors in the interval. The union bound
over all 13,876,596 unresolved candidates and
\(r\) sampled primes therefore costs at most
\[
 \frac{r\cdot13876596\lfloor332192870/61\rfloor}{2^{57}}
 +r\,2^{-128}.
\]
The [two-moment prior](<../experiments/short-transform-332268407/race/common-power/folded-lucas/proth_cm58renew.md>)
assumes \(1.5\le\lambda=\mathbb E H\le2.2\) and
\(\mathbb E H(H-1)\le1.1\lambda^2\) for the prime
count \(H\). Using \(H(5-H)/6\le[1\le H\le4]\)
gives \(869/1500\) before losses. This requires
those assumptions for the unresolved pool.
The two-field lower scenario is **57.82846%**,
and the three-field one 57.77602%. These figures
assume the moments are available in budget.

Using the same 365-day convention as the quadratic
pool, 1,000 setup seconds and 2,300,000 seconds
each for proof and independent replay leave
26,935,000 T4 seconds for all remaining work,
**1.94104 seconds per unresolved label**. This
must include reconstructing the sieve history,
sampling and certifying the field primes, computing
both moments, preparing weights, CRT and decoding,
storage, discards, retries and other overhead beyond
the setup reserve. With equal allocation this is
under 0.971 seconds per field per label before joint
costs. Exponentiation with known \(D_i\bmod p\)
needs at most 126 word multiplications per field.
Direct unit counting needs \(L_i>2^{332192807}\)
gcd probes per label. Factored controls have already
paid for the information the real search needs.
The two field outputs alone give no evidence of
an affordable method to obtain them. Keep the
[392,284.78 T4-year direct estimate](<../experiments/short-transform-332268407/race/common-power/folded-lucas/proth_cm58lowpart.md>)
for this family, including replay. Its assumed
mean 1.78825 and equal independent per-label rates
are distinct from the two-moment prior. No candidates
were eliminated or promoted by these experiments.

### Checks and reproduction

The three deterministic field controls were
2305940865748566017, 2305954059888099329 and
2305967254027632641. Each has a base-three Proth
certificate. On all 255 nonempty subsets of the
five previously certified primes and three known
semiprimes at \(M=295\), the three-field answers
agreed for both schedules. The two-field code
matched every in-capacity subset, and the original
FLINT decoder reconstructed **247** exact lists.
The other eight subsets each had five primes.
Five independent small gcd counts gave the same
prime weights. Two planted positive defects showed
the dangers of a zero in one field and a false
prime in all three. Real proposals always require
a deterministic proof and independent replay.

~~~sh
/usr/bin/time -l nice -n 15 python3 -B absorption_moments.py
/usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -c 'import sys
sys.path.append(sys.argv[1])
import proth_cm58renew as walk
from absorption_moments import sparse
walk.ctx.threads=1
sparse(walk.decode)' '../experiments/short-transform-332268407/race/common-power/folded-lucas'
~~~

Apple M4, Python 3.14.6 and the cached Python 3.12
environment for decoder verification. Three local
runs and one integration replay used 0.86 wall and
0.73 CPU seconds, peak under 32 MiB, plus development
and independent review. After correcting the count
of odd sampling words, one arithmetic replay took
0.24 wall and 0.21 CPU seconds. No new target powers,
GPU, Colab or ranking holdouts.
