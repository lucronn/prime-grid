# Exact range checks on saved quadratic prime-test digits

## Protocol · December 23, 2026

The [seven-plane restart](gfn_family_four_sign_restart.md)
assumes a valid original snapshot and protects against
one altered word. Look for the smallest number of
32-bit words per coordinate that can detect two changes
while representing every digit in the stated range.
Test six fixed residue planes with two check planes.
Require canonical words and an exact magnitude check
on every accepted tuple, including coherent changes.

Use 60 fractional bits in the same six-term level dot
product. Prove a signed 64-bit bound and an exact
fallback rule for ambiguous endpoint comparisons. On
the three matched geometries and three scalar controls
test boundary digits, interior digits, out-of-range
digits and general tuples against an independent
integer reconstruction. Try every pair of damaged
planes and show a concrete two-word miss with seven.
Evaluate the primary publication charge of the
[existing campaign](gfn_family_intervals.md) under
free publication as a scale comparison. Keep retry
costs fixed. Use a single low-priority host thread.

## Why seven residue planes can miss two changes

The first five fixed primes have product D below every
tested digit limit C. The seven-word encodings of 0 and D
agree in those five coordinates. They differ only at the
last fixed prime and the check prime. With eight planes
the product of **any six** exceeds $2C$. Two distinct
digits in $[-C,C]$ cannot agree at six places. A decoder
that accepts only valid eight-word tuples therefore
detects any two altered words.

### Exact acceptance without an unconditional wide lift

Put $V=\prod q$ over the six fixed primes,
$V_q=V/q$ and $u_q=x_q V_q^{-1}\bmod q$. Define

$$
T=2^{60},\quad
s=\sum u_q\lfloor T/q+1/2\rfloor,\quad
l=\lfloor s/T+1/2\rfloor,\quad
x=\sum u_q V_q-lV .
$$

The largest weight fits a signed 32-bit integer.
The six products, their sum and the half-unit bias
fit a signed 64-bit integer. The scaled error
$|s-lT-Tx/V|$ is below $E=\sum q/2$. This makes l
exact for any valid digit since $C/V<1/1024$.
For a general input take $B=\lfloor TC/V\rfloor$
and $g=|s-lT|-B$. Accept the magnitude if $g\le-E$,
reject if $g>E$ and resolve all other cases by the
exact integer x. Independently require canonical
words and the two check congruences. Every accepted
tuple encodes a valid bounded digit. The implementation
cross-checks this decision by solving all eight
congruences in reverse order with arbitrary precision.

### When a whole block can be checked together

In a follow-up to the local bound, allow two check
words for a block. For $p=2^{32}-5$ and $m<p$ payload
words in $[0,p)$, append two residues modulo p,

$$
A=\sum_{i=0}^{m-1}d_i,\qquad
B=\sum_{i=0}^{m-1}(m-i)d_i.
$$

Computing the running sum of the running sums gives B.
The two check columns and the m payload columns are
pairwise independent over the field. After rejecting
noncanonical words, one or two changes must give a
nonzero check difference. A block of all six fixed
planes has $m=12,582,912$. It needs **48 MiB plus
eight bytes** for the entire protected payload.
Check the field ranges and the bounded lift separately.
A global decision requires a reduction and trusted
publication logic. The storage calculation grants no
runtime saving. It detects changes to a valid record.
Input arithmetic faults before protection and incorrect
metadata remain outside this guarantee.

For a single coordinate, deleting any two 32-bit words
must still distinguish the $2C+1$ possible digits.
Thus width w requires $2C+1\le2^{32(w-2)}$.
For each matched case the minimum w also satisfies
$2C+1\le p^{w-2}$. Encode $x+C$ in base p and append
the two sums above. The resulting minimum need not
equal the minimum for storing unconverted field images.

## Checks and limit on the upside

The [integer replay](gfn_family_four_sign_integrity.py)
covered all [six matched cases](gfn_family_four_sign_match.md).
The independent minimum for a two-word guarantee is seven
words on all three scalar cases and the k = 0 signed case,
eight on the k = 1 and k = 2 signed cases. For a concrete
two-word miss in the original seven residue planes take

$$
D=1600946551965843350614330996594671417767755777 .
$$

The 60-bit error bound is $2.855586\cdot10^{-9}$ in
units of V. The exact fallback resolved 121 inside and
24 outside cases, including all 60 deliberate near-boundary
inputs. The fast path handled 12,203 inside and 24,576
outside cases. All 36,924 answers agreed with the
independent reconstruction. The direct code rejected
648 single or paired changes and 48 noncanonical words.
The block check rejected 5,266 single and paired changes
on blocks with 5, 6, 24 and 96 data words. When two
payload words were changed the alterations canceled in
the first sum. The full 48 MiB layout is a size calculation.
The long benchmark still uses the seven-plane code.

The [primary class caps](gfn_family_intervals.md#recount-of-the-existing-schedule)
range from 210,213 to 210,807 publications per job. At
12.853344 ms each, eliminating that entire charge for
1,582,313 primaries while holding other fees fixed would
release 135.477 to 135.859 T4-years, **at most .14532%**
of the conditional estimate. This bound considers only
that line item. Protecting the state inside a longer
segment is more important than further optimizing the
storage of a single checkpoint.

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_integrity.py
~~~

The first replay used 1.37 CPU / 1.45 wall seconds,
peak RSS 89,620,480 bytes.
