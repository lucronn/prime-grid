# Independent checks of the forward progression

## Protocol · 2026-12-19

Test the [Euler sections](prime_row_sections.md),
[boundary cancellation](prime_row_cancel.md) and
[delayed Lambert rows](prime_row_lambert.md) against
direct positive odd representations. All checks concern
exact identities or costs. The criteria for promoting a
reader are equality on all correct controls, an accounting
of all intermediate calculations and a credible price
below the [physical budget](prime_moment_row.md).
Reject a method based on an excessive proved count before
building a production instance. Keep the sampled row and
all prior charges fixed. These checks introduce no ranking
fit or holdout selection.

Use the degree-24 polynomial of the actual row, with
toy Euler strides 8 and 16, lengths 8, 16, 24, 40 and 80,
and final addresses \(M=D(510+l)+3\). Include the
degree-eight version for which the prefix spans all
scalar periods. Build the Euler product by successive
binary shifts, compare the seventh power with direct
norm enumeration and the pentagonal formula, then form
all coefficients of the weighted geometric product
through \(M\). Check the clipped eight-term blocks,
both endpoint injections, low sections, leading orders,
dyadic carries, and the three field evaluations of the
packed result. Check overlaps at lags 1, 2, \(D,2D,7D\)
by signed divisors. Evaluate the scalar fold for orders
255, 85, 51 and 1. At an order dividing the length
check cancellation of coincident endpoints. Compare
the two-block binary recurrence after zero, all-one
and nonconstant trailing states, then drop the second
boundary or reverse the weight incorrectly. Require
a discrepancy for each erroneous shortcut.

For the strict-divisor experiment take \(A_0=4735\),
\(m=24,\Delta=1,l=8\), field modulus \(T^4+T+1\)
and phase \(T\). Compare the first 16 answers of the
delayed series through divisor 72, the factor incidence
and the norm bits. Check the duplicate type at five,
computed binary ranks, the eight primitive pole sets
at primes 37 through 67 and the finite recurrence order
through divisor eight on 256 starts. Compare with the
incorrect undelayed rays. Count time and memory on
one low-priority local thread.

### Additional controls after the first comparisons

The first phase check used the polynomial-basis element
2 for both generators. In degree eight the selected
primitive generator is different. Use the generator
defining each quotient and check all roots explicitly.
The original undelayed test was insensitive. The only
eligible divisor above the smallest square-root cutoff
through 72 is 71, and its previous multiple seven
modulo 24 is \(71\cdot65=4615\), below 4735.
Add a second 16-start panel beginning at exactly 4615.
Require that the delay repair its first coefficient,
and compare all 16 against direct norms. Also verify
the cleared-denominator section equation through its
actual last address by expanding the numerator before
taking the selected section.

## Results

The [single-thread replay](prime_row_forward.py) verified
65,272 binary coefficients against the positive norm
enumeration, 50 signed-divisor overlap counts, 150 active
section products with 100 carries, and 2,571 stencil
terms and 887 injections in total. The two quotient
degrees gave 130,544 packed coefficient checks, 10,892
cleared section coefficients, 84 blocks, 60 field phases
and 40 scalar folds. All 60 trailing states returned
the same respective normalized words. Omitting the
second boundary changed 40 answers. Reading in the
wrong direction changed all 20 packed answers.

The 16 original starts yielded 124 nonempty strict-divisor
rows over 128 labels and 39 missing ranks in total.
The delayed and direct answers agreed. All eight primitive
pole sets survived, and the 256-term restricted sequence
had linear complexity 11. The 16 additional starts
reproduced the expected single failure of the undelayed
variant at 4615. These are algebra checks at small sizes.
The physical obstructions and their scopes are derived
in the three linked notes.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_row_forward.py
~~~

Four runs including the generator error and the
insensitive negative control used 3.33 M4 CPU seconds,
3.45 summed wall seconds and 52,330,496 bytes peak RSS.
