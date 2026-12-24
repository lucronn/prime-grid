# Eight rotations after the early power of two

## Protocol · December 23, 2026

Try to decide whether to pay for a full Euler test after
only the power-of-two part. The two norm representations
supply an eighth root of unity without a modular square
root search. On the [signed grid](gfn_family_four_sign_units.md)
a cheap predictor at this point could save nearly a whole
power per rejected composite. The [earlier comparison theorem](gfn_mixed_checkpoint.md)
allows rescaled exponents on other primes. The following
test uses actual smaller integers on disjoint groups of
physical coordinates.

* A geometry-only count gave 38,567 primitive-direction
  and scale pairs with $s$ prime, $s=7\bmod8$ and
  $2|a^2-2b^2|<s^2$ in the independent three-weight grid.
  Keep both signs. Use the [same squarefree blocks](gfn_family_four_sign_transfer.md)
  as before. Use blocks 0–23 at $m=4$ for training and
  24–47 at $m=8$ for the transfer test. Reserve 48–63
  and all larger m. The squarefree grouping keeps common
  heights, directions and both signs together. Check
  distinct values and the strict proof bound on every
  input. Use no further outcome at the target exponent.
* Give each rule exactly the same screen through 4,095.
  Verify the screen independently on a sample by direct
  remainders. Classify every remaining input by an Euler
  failure or a two-curve abscissa certificate. Resolve
  any inconclusive case by deterministic FLINT primality.
  Verify a fixed subset of the positive certificates
  independently with FLINT. Inject damaged witnesses.
* For $P-1=2^v u$ with u odd compute
  $z=-3^{2^{v-1}}\bmod P$. At a prime, $z^u=1$.
  From $P=(1+t)^2+(K-t)^2=(1-K+t)^2+2x^2$
  take $i=(1+t)/(K-t)$, $j=(1-K+t)/x$ and
  $w=(i-1)/j$. Then $w^2=i$. Ask the eight Jacobi
  signs of $z-w^b$ for $0\le b<8$ in that order.
  Continue every input with a missing inverse or zero
  sign. Also test the labels against the full binary
  affine span and count the eight-bit patterns represented
  among primes. Check the powers and signs independently
  on samples.
* Choose one nonempty subset of these eight signs and
  one orientation on training data. Maximize prime
  recall divided by continued fraction plus $1/158$,
  with the smallest mask then the positive orientation
  first on ties. Exclude the uniform fallback during
  fitting. A negative Jacobi sign is a one bit. The
  optimistic short-prefix price approximates the
  $2^{21}$ plain steps on this physical subset. Charge
  everyone for it and restart accepted inputs at full
  price. Also report the actual reduced prefix fraction
  and the effect of free continuation from the early
  power. Grant free feature extraction for the model.
  The effect is on relative work per prime in the
  same population. Keep the unconditional test as
  baseline.
* Freeze on the first panel, then require at least 1%
  projected saving and a positive 95% lower endpoint
  on the transfer panel. Resample whole squarefree
  blocks 9,999 times with the rule fixed. Compare the
  observed hits to 9,999 permutations of labels within
  these blocks at one-sided level .025. Use seed
  2026122391. The training maximum and the best fit
  after seeing transfer outcomes are descriptive.
  No prediction may exclude numbers with a guarantee
  without a proof. Work offline on one low-priority
  thread. A win still needs independent confirmation
  and pricing of the symbols, restart and verification.

## Fixed-base counterexamples · protocol after the transfer test

The trained rule retained 253 of 495 primes. Each panel
had full affine rank, while some words had no prime
examples. Test whether **any** Boolean function of eight
nonzero signs could safely exclude inputs across these
smaller norms. This is an existence test without fitting,
significance estimates or prediction credit.

Fix $s=991$, the positive branch, $a=2\bmod4$, b odd,
primitive and $2|a^2-2b^2|<s^2$. These heights are below
$s^4/2<833544587590$, disjoint from the physical grid and
the reserved panels. Keep the strict certificate size
condition and use exactly the same screen through 4,095.
For each of $m=4,8$ try to find both a proved prime and
a witnessed composite for **every** word. Hold the exact
valuation v at 6 and 9 respectively. Search up to $2s$
on each axis and report gaps. Check retained examples
using a second sign implementation and the two-curve
proof, with an independent FLINT check at every sixteenth
prime word in numerical order. Keep base three throughout.

## Decision

The [frozen rule](gfn_family_four_sign_octants.py) chose
mask 222 with positive product. Continue when the product
of signs at rotations 1, 2, 3, 4, 6 and 7 is positive,
or the word is missing. The apparent **7.97% saving**
became **0.97% extra work** on the second panel.
On 7,528 selections the rule retained 253 primes,
against 252.31 expected by uniform selection and
252.73 under shuffling within blocks. It missed 242
proved primes. Retire this ranking.

| Quantity | Training, m = 4 | Transfer, m = 8 |
| --- | ---: | ---: |
| Distinct signed inputs | 28,868 | 29,090 |
| Screen survivors | 14,444 | 14,769 |
| Euler failures | 13,502 | 14,274 |
| Proved primes | 942 | 495 |
| Selected | 7,204 | 7,528 |
| Primes retained | 517 | 253 |
| Relative lift in prime rate | +10.0407% | +0.2736% |
| Words on primes, of 256 | 250 | 217 |
| Missing inputs, all composite | 8 | 44 |
| Prefix as share of binary squarings | 1.9105% | 1.4103% |

The fixed-rule 95% block interval for projected saving
was **−10.19% to +6.80%**, permutation tail .5116.
Only 24 groups enter that interval. The shuffle assumes
exchangeable labels within blocks. Paired signs and shared
scales can still be dependent. The exponent and the set
of directions change together. Choosing again after seeing
the second panel would suggest mask 138 with negative
product and 9.07% saving. This is a hindsight fit.

### Cost and supply

Write q for continued fraction, R for prime recall and
f for the cost share of the prefix. With restart the
saving is $1-(q+f)/R$. Free continuation gives
$1-(q+(1-q)f)/R$. On transfer with $f=1/158$ even
free continuation costs an extra .3342%. With the
actual reduced binary lengths the extra work is 2.4863%
or 1.0821%, respectively, summing costs individually.
Continuing with the odd power of z generally needs
multiplications by a large residue. All estimates also
give the eight symbols and inverses for free.

At target $m=2^{22}$ on the odd scales in this study,
the [valuation formula](gfn_family_four_sign_support.md)
gives $v-1=2097175+\nu_2(a/2)$. Since $a<1087000/675$,
the prefix needs at most 2,097,184 squarings. A full
binary Euler power needs at least 332,192,805. The
prefix is at most .63132% by this count. At small m
the implementation measures v directly from each input.

This particular slice has at most 77,134 signed inputs
before screening. Under the [86-bit projection](gfn_family_four_sign_window.md#retention-and-price)
of 1,522,712 equal independent jobs at 50% gross odds,
even granting every input deep passage would give about
3.45% gross discovery probability on this slice. A perfect
rule with the stated restart price could displace at
most about 5.03% of that modeled campaign. The proof
and verification work would still be required.

### Why the labels are rigorous

Every input met $F^8>256P$ for $F=s^m$. The
[divisor progression](gfn_family_four_dual_norm.md#the-integer-and-its-progression)
permits the small screen to use primes one modulo $8m$.
Direct remainders at all primes through 4,095 checked
598 samples. A prime would have $(3/P)=-1$ by
$P=1\bmod4$ and $P=2\bmod3$. Thus failing the Euler
power proves compositeness. Also $z^u=1$ at a prime
since u is odd. Integer powering checked 302 sampled
Euler results. A separate reciprocity implementation
checked the signs on samples with valid inverses.

For a pass use the two curves in the
[dual norm proof](gfn_family_four_dual_norm.md#certificate).
For each proposed abscissa require the curve discriminant
and the abscissa to be units. Require the projective
$[F]Q$ to have zero denominator and unit numerator
and $[F/s]Q$ to have unit denominator. These checks
use only the abscissa, dispensing with an ordinate.

For each prime divisor p of P an abscissa lifts to
a point over the quadratic extension with Frobenius
sign $\epsilon_d=\pm1$. The order checks give exact
order F on every reduction. Both endomorphisms
$\psi_d^2=[-d]$ are defined over the corresponding
base fields since $p=1\bmod8$. Hence each preserves
its sign group. Neither $-1$ nor $-2$ is a square
modulo the prime $s=7\bmod8$. The two vectors
$Q,\psi_d Q$ span full F-torsion by independence
modulo s. With the trace notation of the dual norm
proof, $F^2$ divides $p+1-2\epsilon_d u_d$ on each
curve. For $p\le\sqrt P$ the two signed traces differ
by at most $4\sqrt p<F^2$ and must agree. The norm
identities then force $v_1^2=2v_2^2$, impossible for
prime p. This proves primality even with different
signs on the two curves.

At a prime the rational s-primary group has two
equal invariant factors. Indeed its subgroup killed
by s has no invariant line for the endomorphism, so
the factors cannot have different exponents. For
curve order $s^{2e}c$ with c prime to s, multiplication
by $cs^{e-m}$ projects a rational point to order
dividing F. Try small x with positive quadratic
character and verify the result. All 1,437 passes
supplied both witnesses. FLINT independently proved
16 sampled primes. Both zero and reduced-order
substitutions failed in all 64 damage trials. The
[shared verifier](gfn_family_four_sign_verify.md)
reuses the first point multiple.

### Every word occurs with each label

On the original panels the augmented binary rows
had full rank nine and every word present on a prime
also appeared on a composite. The
[fixed-scale enumeration](gfn_family_four_sign_fixed_words.py)
found **all 256 words on each label at each m**.
It visited 23,082 and 39,178 screened inputs,
respectively. Each of the 1,024 examples was rechecked,
including the signs, and 32 primes also passed FLINT.

| m | Word | Prime coordinates (a,b) | Composite coordinates (a,b) |
| --- | --- | --- | --- |
| 4 | 00 | (386,87) | (554,5) |
| 4 | ff | (102,29) | (418,27) |
| 8 | 00 | (386,141) | (470,3) |
| 8 | ff | (486,17) | (374,1) |

Thus every Boolean rule rejecting any complete word
would lose a prime in each fixed-scale family. This
is an exact obstruction at those exponents. A relation
using the target exponent specifically remains open.

### What the rotations encode

In the defining embedding at a prime put
$X=\alpha^m$, $Y=\bar\alpha^m$, so $XY=K$ and
$X^2+\sigma\sqrt2 X+1=0$. Substituting
$t=\sigma(X-Y)/\sqrt2$ gives
$K-t=(1+t)X^2$ and $1-K+t=x(X^{-1}-X)$.
Consequently $i=X^{-2}$, $j=X^{-1}-X$ and
$w=X^{-1}$ whenever defined.

Even at a target prime, odd order of z and the
nonsquare property of the base alone permit **all**
words. To see this let $D=2^v$ and vary $z=L^D$ over
the odd subgroup. Every such z equals $-c^{D/2}$
for some nonsquare c by cyclicity. For each nonempty
subset B of the eight indices the polynomial
$\prod_{b\in B}(L^D-w^b)$ is squarefree of degree
$|B|D$. Its quadratic character sum has absolute value
at most $(|B|D-1)\sqrt P$ by the Weil bound. Expanding
the eight sign indicators and removing zero arguments
leaves at least
$P/256-4D\sqrt P-8D-1$
values of L for every word. This is positive at the
target by the bound on v above. This argument varies
the base. The explicit smaller examples keep base three.

### Reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_octants.py
probe gfn_family_four_sign_fixed_words.py
~~~

On one low-priority M4 thread the first run took
8.19 CPU / 8.41 wall seconds, peak RSS 241,483,776
bytes. The fixed-scale check took 9.37 CPU / 9.40
wall seconds, peak RSS 88,850,432 bytes. The
[13-cell follow-up](gfn_family_four_sign_centers.md)
reproduced the original counts and scores. All work
used smaller integers and local CPU time.

## Publication replay

The first fixed-scale loop stopped just below the
endpoint a = 1,982. Including it added 24 screened
visits at m = 8. The final totals are **23,082 and
39,178**. All 256 words again have both labels at
both exponents. The fixed-scale replay used 9.47 CPU /
9.51 wall seconds. A second count separately tracking
the endpoint reproduced the difference in 9.42 CPU /
9.53 wall seconds. The full panel replay through
the center study reproduced all ranking results.
