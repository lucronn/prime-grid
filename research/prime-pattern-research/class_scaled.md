# Can the three shifts that factor 38911 scale?

## Protocol · 2026-12-16

The [small positive example](class_translates.md) used
\(n=11,\ k=19,\ x=608,1216,1824\). For odd \(n\), set
\(T=2^{(n-3)/2}\), so \(Q=2kT^2,\ N=8kT^2-1\).
Those three shifts are \(x=2kTi,\ i=1,2,3\). Test
this scaling as a way to move past the small-shift
bound. The exact identity to investigate is
\[
 Q+x(x+1)=2kT\big((1+2ki^2)T+i\big).
\]

* For the original triple, check both gcd signs and
  determine whether the observed square is part of an
  identity or an isolated solution. Check if individual
  nonunits reduce to ordinary small factors by eliminating
  \(T\). At target, count how often the triple could
  possibly be productive before trying to find it.
  Try excluding all multipliers by local quadratic
  characters or partner restrictions. Only pursue a
  full census if the analytic upper bound leaves a
  material possibility of useful enrichment.
* For \(1\le i\le127\), compare the Taylor test for
  distinct slopes \(2ki+1/i\) to the grouped-prime
  argument. A large prime dividing \(k\) must divide
  \(T+i\) for an odd relation. Bound the number of
  admitting inputs through the full range. Try to
  reuse a prime count or cheaper upper bound. Stop
  this route if fewer than 10% of the TF28 block can
  admit a relation even with free extraction. For
  wider choices examine what happens if several
  slopes coincide or a common small translation is
  added to the scaled shifts.
* On the existing \(k=1\bmod3,\ 1\le k\le64\) grid
  use \(n=7,9,11,13,15\) as development controls,
  with \(17,19,21,23\) as the next transfer check.
  Assign each repeated integer to its earliest
  exponent, dropping its later occurrences from
  comparisons. Report any overlap with earlier
  experiments as a reused control.
  Test the fixed triple first and the full set of
  nonempty subsets of \(i=1,\ldots,15\) second.
  Verify every reported relation by integer square
  root and both gcd signs, recording any individual
  factors separately. Use the character join for
  small examples and cross-check with direct subset
  products or exact elimination. Compare uniform,
  TF997, individual gcds and both square screens on
  the same unique TF64 survivors with a Lucas proof
  and U replay. Charge all diagnostics separately.
  No holdout from a ranking study is needed.
* The meaningful result is the extra composites
  eliminated relative to the cost of a stronger sieve
  on the same candidates. No inference from toy
  frequencies to the target without a mechanism.

## Extended protocol before the census

Count eligible primes through \(2^{28}\) in one pass
over the prime list. For each odd prime use the least
positive residue of \(-T\); record all through 3, and
those through 127 above 127. Check the first million
independently. Generate possible squarefree kernels
of the multiplier for the triple, then test quadratic
residues of the actual product at small primes on this
restricted pool. No new full sieve on candidates.

Also allow a separate \(b\) per term, with
\(x=2kiT+b,\ 0\le i,b\le127\). Positive translations
give quadratics and \(b=0,\ i>0\) gives linear terms
after stripping \(2kiT\). Count all exceptional \(k\)
with a reducible quadratic via a difference of squares.
Use a Taylor test for at most 20 entire grids together.
Try a bound by counting signatures of ten-subsets of
relations. If a relation uses a linear term, its
signature on primes above 127 uses at most three
primes from the eligible list. Otherwise project
independent incidence rows to quadratic pivots.
Verify the identities, dimensions and height limits
on exact small data and keep nonunit gcds separate.
This tests up to 16,384 possible shifts per candidate.
Record weaker bounds when the proof falls short.

## The observed triple

Write \(E=(n-3)/2\), \(T=2^E\), \(N=8kT^2-1\),
\(F_i=(1+2ki^2)T+i\). For \(T=16,\ k=19\),
\[
 F_1=25^2,\qquad F_2=2\cdot35^2,\qquad
 F_3=19\cdot17^2 .
\]
The common multiplier is \(2kT=608\). The square
root of the three norms is 1,374,688,000. Multiplying
by eight and taking the difference and sum with
10,804,546,689 gives gcds 167 and 233 with 38,911.

This specific mechanism has a unique scale. If
\(k=T+3\) then \(F_3/k=18T+1\). For this to be an
odd square \(v^2\), the consecutive coprime integers
\((v-1)/2,(v+1)/2\) multiply to \(9\cdot2^{E-1}\).
For \(E\ge1\) the only consecutive choice is 8 and
9, forcing \(E=4\). This argument concerns just that
one choice of multiplier and square classes.

### Fixed triple at the target

Use \(E=166096402,\ B=2^{28}\) and \(k=1\bmod3\)
as in the [measured block](eta.md). A square product
requires \(2kT F_1 F_2 F_3\) square. At two the \(F_i\)
have the square classes of \(i\), since after stripping
the power of two their odd parts agree modulo eight.
Thus \(3k\) must be square in the 2-adics. Writing
\(k=dv^2\) for squarefree \(d\), this forces odd
\(d=3\bmod8\). Also \(d=1\bmod3\), hence \(d=19\bmod24\).
Every prime of \(d\) must divide some \(F_i\), so
\(p\mid T+i\) for at least one of the three indices.

The [segmented prime scan](class_translate_sieve.c)
uses one short modular power per odd prime through
\(B\), without constructing \(T\). Excluding three,
the eligible primes are
\[
 5,13,1033,1109,1381,3761,6271,156229,178613,
 232681,306193,969481,63611389,95871917,98002601.
\]
Their squarefree products through \(B\) number 88.
The four possible kernels are 81,523, 8,660,251,
84,213,259 and 117,926,155. They leave 44 multipliers
before TF28. Testing whether the product is a square
or zero modulo each prime from 5 to 53 leaves seven
at 23, one at 29 and **none at 53**. The independent
check rebuilt \(N+(2x+1)^2\) directly for all 44.
The fixed triple is impossible on this block.

## Individual gcds

Let \(x=2kiT+b\) and \(z=2b+1\) with \(0\le i,b\le127\).
Each common factor of \(N\) and \(2x+1\) divides
\(2ki^2-z^2\), by squaring \(4kiT=-z\bmod p\).
The difference is odd, nonzero, and below \(2^{43}\)
in magnitude. Thus even with translations the
individual gcds only find factors below that size.
At \(b=0\) there is an exact smaller test
\[
 \gcd(N,2x+1)=\gcd(2ki^2-1,2T+i).
\]
Subtract \(2T(2x+1)\) from \(iN\) to get \(-i-2T\)
and substitute \(2T=-i\) for the reverse direction.
This gives a short modular power even at target size.

An independent argument rules out any individual hit
on the first two indices beyond TF28. If \(i=1\),
a prime \(p>B\) has to equal \(2k-1\), hence is
one modulo six. If \(i=2\) then \(p\mid 2^E+1\)
and \(p=1\bmod4\). Write \(8k-1=pd\).
Since \(d<8,\ d=3\bmod4\) and \(3\nmid 8k-1\),
\(d=7\), so \(p=1\bmod24\) and \(p<8B/7\).
In either case the order of two is \(2h\), with
\(h\mid E+2-i\) and odd quotient. Check \(p=1\bmod2h\)
together with the previous residue classes. There
are three and 40,143 progression entries respectively
after dropping \(h<28\). For \(h=94,554\) the gcd
of the product of the progression entries with
\(2^h+1\) is 18,805 and 5,545 respectively, below
\(B\). For all remaining entries direct powers fail.
The third individual shift and the wider set may
still find small factors. Their full census would
evaluate up to 127,243,681,792 pairs on the mixed grid.
The caps below charge square relations separately.

## From one triple to entire grids

For an ordinary multiplier, \(2k=2\bmod3\) is nonsquare.
So \(N(T)=8kT^2-1\) is primitive and irreducible over
the rationals. If the product of shifted norms is
identically a polynomial square \(G(T)^2\), Gauss's
lemma makes \(G\) integral. Modulo \(N(T)\) we have
\[
 \prod(2x_i+1)^2=(2^sG(T))^2.
\]
The quotient over the rationals is a field, forcing
one global sign. By primitivity the signed difference
is divisible by \(N(T)\) over the integers. At any
integer specialization the opposite sign recovers only
the gcd already present in the product of individual
terms, since the modulus is odd. This applies to any
polynomial shifts with integer coefficients at fixed
\(k\). A productive relation among units has to be a
square only after specialization.

### Taylor precision with mixed degrees

Strip the origin \(x=0\) to its constant squareclass
\([2k]\). A positive \(i\) with \(b=0\) contributes
\([2ki]\) times the linear factor
\(1+(2ki+1/i)T\), since \(T\) itself is square.
All these slopes are distinct across all \((k,i)\)
by their fractional part and then their integral part.
For positive \(b\), put \(c=b(b+1)\). The norm is
\[
 c+2ki(2b+1)T+2k(1+2ki^2)T^2.
\]
Divide by \(c\) and keep its squareclass separately.
Every normalized factor has constant one and coefficient
denominators dividing \(L=\operatorname{lcm}(1,\ldots,128)\).
The two complex slopes of a normalized quadratic have
absolute value below \(2^{40}\). For real slopes use
their nonnegative sum, for a conjugate pair use the
square root of their product.

Apply the [Taylor test at zero](class_translates.md)
to a product of total degree \(s\) with \(X=T\)
and coefficient bound \(2^{40}\) on the slopes.
The circle estimate uses the complex linear factors.
For denominators use the rational expansion before
factoring. The order-\(j\) coefficient in the square
root has denominator dividing \(4^j L^j\) by expanding
in powers of the nonconstant part of each polynomial.
Thus \(K=4^{\lfloor s/2\rfloor}L^{\lceil s/2\rceil}\)
still clears the requisite denominators. The same
argument works with repeated factors whenever the
product has at least one odd-multiplicity irreducible
factor. The polynomial minus the square of its Taylor
truncation is then nonzero. A full grid has degree
at most \(2\cdot127\cdot128+127=32639\). The bound for
twenty full grids is 155,361,680 bits, below \(E\).

### Untranslated shifts

For every relation the squareclass of the normalized
product equals the class of the stripped constants.
For an even number of terms \(2k\) cancels. For an
odd number every prime \(p>127\) of odd valuation
in \(k\) must divide some \(T+i\). Of all the primes
above 127 through \(B\), **209** qualify, with sum
3,370,190,207. Through \(2^{20}\) the independent
prefix has 149 with sum 12,069,187.

All normalized products are one modulo eight at two,
so their squareclasses satisfy three independent local
conditions, even valuation and trivial odd unit class.
The primes 2, 3 and 5 witness independence. At most
\(\pi(127)-3+209=237\) dimensions remain. If 238
multipliers each had a relation, a nonempty subset
would multiply to the trivial squareclass. Its linear
factors are distinct across inputs. The Taylor test
through \(238\cdot127\) terms needs just 7,072,914
bits, a contradiction. The earlier large-prime pairing
argument alone, grouping above \(2^{14}\), gives the
weaker cap 2,021 at 112,809,566 bits. Including the
origin is safe since it cannot be the only shift.
The maximum yield gain from these relations is
\(7766338/(7766338-237)<1.000031\).

### Exceptional quadratics

The discriminant divided by four is \(k^2i^2-2kc\).
At \(i=0\) it is negative. For positive \(i\) write
\(k=dv^2\), \(d\) squarefree. A rational root requires
\(d\mid2c\) and
\[
 (vi-w)(vi+w)=2c/d .
\]
Enumerate all such divisor pairs with the same parity
and all divisors \(i\) of their half-sum in range.
An independent enumerator uses \(C=c/2\),
\(q=(ki-\sqrt{k^2i^2-4kC})/2\) and \(r=iq-C\).
Then \(q^2=kr,\ 0<r\le C,\ r\mid C^2\), and
\(i\mid r+C\). Both gave exactly 18,080 triples
on 5,605 multipliers, with at most **1,678** left
after requiring \(k=1\bmod3\) and removing powers of
two. All 322 hits at \(k\le512,\ i,b\le15\) were
also checked by direct discriminants. The remaining
argument simply grants every exceptional multiplier
a successful relation.

For any other \(k\) the quadratics are irreducible
and distinct up to scaling within the grid. A shared
root would annul \((x-x')(x+x'+1)\) for two distinct
shifts, a nonzero product of rational polynomials of
degree at most one each. Across multipliers at a fixed
\(b\), the normalized linear coefficient fixes \(ki\)
and the quadratic then fixes \(k\). This works at zero
index too. For a single common positive translation
the norm classes depend only on the parity of the
number of terms. Thus at most one unexceptional input
can have a relation if all its terms use that same
translation. For \(b=1,2\) there are no exceptional
ordinary inputs.

### Arbitrary mixtures

Choose one relation per admitting nonexceptional input.
Represent each by its incidence row on irreducible
normalized factors, with parity entries. The stripped
constants give a second binary vector of prime parities.
A dependence of these second vectors involving at most
20 inputs must give a dependence of the incidence rows,
by the Taylor test. This allows collisions of normalized
quadratics across different translations.

* A row containing a linear factor has a private column.
  Thus different ten-subsets of these inputs have
  distinct squareclass sums. The origin contributes
  another copy of \(2k\) to the constants. If the number
  of copies is odd, a prime above 127 with odd valuation
  in \(k\) must divide \(T+i\) for a selected linear
  factor, since every positive translation reduces
  to \(c\ne0\bmod p\). If even, \(k\) cancels.
  Each multiplier uses at most three such primes
  since \(131^4>B\). Counting subsets of at most 30
  of the 209 primes and \(2^{28}\) possible small-prime
  vectors gives a cap of 134,842 inputs.
* Sharpen this count using the product of ten
  multipliers, at most \(2^{280}\). Charge each
  distinct large prime \(p\) the integer
  \(\lfloor8\log_2p\rfloor\), computed as the bit
  length of \(p^8\) minus one. A descending subset-sum
  recurrence counts 2,626,873,561,002,914,521,070,508,834
  supports of weight at most 2240. For each large
  support the three local bits at two again leave
  at most \(2^{28}\) small signatures. Inverting the
  ten-subset count gives at most **17,414** inputs.
* Without a linear factor the signature uses only
  primes through 127, including when the origin
  participates, by the same odd-valuation rule.
  Take independent incidence rows. Their ten-subset
  sums must be distinct, so the rank is at most 36
  since \({37\choose10}>2^{28}\). Projection to
  pivot columns meets each nonzero row. Each pivot
  can occur at most once per translation across inputs.
  This gives at most \(36\cdot127=\mathbf{4572}\)
  such inputs.

Including the 1,678 exceptions, at most **23,664**
multipliers can admit a square relation among all
16,384 shifts. Even with free extraction and a useful
gcd every time, this improves tests per prime by at
most **1.003057×** on the whole mask. This is below
the prespecified 10% coverage cutoff. Individual gcds
could also remove small factors. Their actual coverage
at target remains unmeasured.

## Reproduction and cost

~~~sh
clang -O3 -std=c11 -Wall -Wextra -Werror class_translate_sieve.c -o /tmp/prime-scaled-332192807
nice -n 15 python3 -B class_scaled_bounds.py /tmp/prime-scaled-332192807
nice -n 15 python3 -B class_scaled.py
nice -n 15 python3 -B class_scaled_check.py
~~~

The [target check](class_scaled_bounds.py) runs the
new prime scan and verifies the prime list prefix,
the triple, individual order progressions, coefficient
heights, reducible triples and occupancy bounds.
The default scan also reproduced the previous
41,253 eligible primes and all four mask counts.
The [separate checks](class_scaled_check.py) reconstructed
the triple exclusions from the original squared shifts,
matched 12,288 subset budget cases, tested 888 nonsquare
mixed products and found one polynomial square among
the 889 distinct-subset controls. They also checked
seven deliberate repeated-factor identities. The
prime-researcher review independently checked the
isolation argument, polynomial specialization, mixed
grid proof and exception count. Another review supplied
the first two individual order exclusions.

The [small controls](class_scaled.py) enumerated all
products using a quadratic-character join followed by
exact square roots. Prime-valuation elimination agreed
on every kernel. Keep each integer at its earliest
exponent. The development grid reuses earlier small
inputs, including the motivating example. The transfer
grid tests this particular rule on higher exponents.
These are arithmetic censuses without a fitted score,
confidence interval or target-rate inference.

| Block | Distinct | TF64 | Primes | Uniform | TF997 | Individual | Triple | All subsets |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7–15 | 86 | 41 | 29 | 41 | 29 | 41 | 40 | 40 |
| 17–23 | 64 | 22 | 9 | 22 | 13 | 21 | 22 | 21 |

The last five columns count full tests. Every method
preserved every prime, checked by trial factorization,
Lucas proof and independent U replay. The fixed triple
and the full grid include their own individual gcds.
The only additional factor from a square after TF64
was on 38,911. The sole transfer removal came from
individual gcds 71 and 103 at 411,041,791. TF997
caught both inputs. No product on a transfer survivor
was square. Before TF64 there was one relation per
block, the second on an input already exposing an
individual factor.

One run in the same order of methods gave 0.263,
0.612, 0.344, 0.311, 8.621 ms through replay on
development and 0.111, 0.192, 0.153, 0.138, 3.562 ms
on transfer. The separate label and arithmetic audits
took 13.61 and 12.43 ms. These tiny timings vary
with scheduling. On Apple M4, clang 21 and Python
3.14.6 the three runs above cost respectively 1.28,
0.12, 0.17 s wall and 1.25, 0.10, 0.16 CPU seconds,
each below 35 MiB peak RSS. The first includes the
compiled prime scan. Replaying the old sieve took
another 2.09 CPU seconds. No GPU or Colab use.
The [one-year model](eta.md) still has 20,632,909
seconds for generation, sieving and extraction after
reserves and two proof paths at the historical
throughput. The present results give no measured
discount to the 325,150 T4-year uniform estimate.
