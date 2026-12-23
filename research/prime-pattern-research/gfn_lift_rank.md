# Signs inside one fixed dyadic projection

## Protocol · December 21, 2026

At an actual prime \(p=B^L+1\), take a common witness with
the same order and the same projection to \(A=2L\) as three.
Fix its entire odd projection as well. For \(B=2^s d\),
d odd, \(F=2^{sL}\), let \(x\) be its \(d^L\)-th power.
Study \(\chi(1-x^{2^j})\) at every level down to the known
projection. A single predictable early sign could save part
of the plain suffix. Require a proof before using any sign
to reject a candidate. Charge the conversion to a pure
dyadic root on the actual mixed schedule.

* Predict exact affine rank from the cyclic binary valuation
  of one word. Use the last 64 possible lifts to bound that
  valuation without enumerating a longer word. Check whether
  the first pair of lifts always has two negative signs.
  Reject this stronger conjecture at one counterexample.
* Use every multiple of 16 below 4,096 coprime to three,
  \(L=2,4,8\) and separately \(L=16\) for transfer. Apply
  the same trial sieve through 43 before collecting any
  signs. Require complete predecessor-order certificates
  for every positive label. For every prime check the
  64 lifts of the actual projection of three by direct
  powers against folding the bottom signs. Preserve the
  original odd projection by CRT. Compare binary elimination
  against the claimed affine rank and record valuations.
  Check the complete word on the first prime with \(s=4\)
  in each of the first two ranges. Do not fit a predictor
  or assume that comparison-prime frequencies transfer.
* For comparison primes test the stronger prediction of
  free sign assignments after conditioning on suitable
  low-order Galois data. Enumerate every word at lengths
  four and eight for the iterated cyclic differences.
  Then use \(A=4,\ F=32,\ p=161\bmod960\), keeping
  \(3^{(p-1)/5}\ne1\) and a positive terminal sign.
  Check the first 4,096 such primes below \(2^{28}\)
  for occupancy of all 128 even words. A missing word
  fails the finite coverage check. A failed algebraic
  identity on either panel rejects the implementation
  or proof. Use one low-priority M4 thread, no GPU,
  cloud or physical candidate tests.

### Checks added after the first pass

The four panels contained 93 prime rows, all with valuation
at most seven. Equal integers can occur at different L when
the shorter exponent uses a square base. Audit overlap on
all raw rows by assigning each integer to the lowest L in
the list. Keep all rows as algebraic checks, count fresh
integers separately for the transfer panel and report any
exceptions among them. On the previously defined small word
spaces check that the sign at a fixed orientation has full
joint support on every level of width greater than c under
the c-fold differences. No claim of independent trials.

## Exact rank on an actual prime

Assume \(L\ge2\) is dyadic, \(16\mid B,\ 3\nmid B\).
Write \(p-1=FD,\ D=d^L,\ n=F/A\). Three is a nonsquare,
since \(p=17\bmod24\). Put \(x=3^D,\ R=x^n\), a primitive
A-th root and thus an odd power of B. Keep both R and the
full odd projection \(3^F\). For each \(i\bmod n\) choose b
by
\[
 b=(1+A)^i\bmod F,\qquad b=1\bmod D .
\]
Use \(3^b\) for **every** multiplication. All powers
retain their original orders since b is a unit modulo FD.
The [side endpoints](gfn_prefix_common.md#changing-the-same-witness-throughout)
at every exponent divisible by \(F/A\) agree with the
originals. This works even if a side failed at three.
By the lifting lemma the order of \(1+A\bmod F\) is n,
so the modified dyadic images run through every lift of R
exactly once. These are mathematical variations of the
witness on one field. Three itself supplies one orientation.

Encode a negative sign by one. Form the binary word
\[
 f_i=[\chi_p(1-x^{(1+A)^i})=-1],\qquad
 V=\mathbb F_2[T]/((1+T)^n),\quad f=\sum_i f_iT^i .
\]
Let \(\Delta=1+T\) and \(v=\operatorname{ord}_\Delta f\),
with \(v=n\) for zero. For j squarings set \(k=n/2^j\).
The word at that level on the same n orientations is
\[
 f_j=\Delta^{n-k} f .
\]
Indeed indices congruent modulo k give exactly the roots of
\(Z^{2^j}=x^{2^j(1+A)^i}\). Their product of one minus
the root is one minus the right side. This folds the bits
by residue class, then repeats them, multiplying f by
\((T^n-1)/(T^k-1)\). This adapts the
[Proth orbit calculation](prime_prefix_character.md#an-exact-test-on-a-single-finite-prime)
to the single fixed orientation modulo A.

* If \(k\le v\), the signs are all positive. At \(k=v+1\)
  they are all negative. Otherwise both signs occur.
* The affine rank of **any** set of these level columns is
  the number of its distinct widths \(k>v+1\). Indeed their
  valuations \(n-k+v\) are distinct and below \(n-1\), the
  order of the constant ones. Thus every affine restriction
  comes from individually constant columns. This says
  nothing about nonlinear restrictions on one prime.
* The folded k-bit word is f reduced modulo \(\Delta^k\).
  Its valuation is exactly \(\min(v,k)\). A single negative
  at width k suffices to certify full affine rank on every
  strictly larger width. Whenever a nonzero folded word is
  available its exact valuation determines all the ranks.

At \(k=1\) the [terminal character](character.md) of
\(1-R\) is positive, so \(v\ge1\). The two signs at
width two agree. They are negative exactly when \(v=1\).
Both cases occur even on the actual integer family. This
leaves a universal upper bound smaller than n on the
physical grid open.

## How much Galois information predicts one sign?

There is a sharp comparison-prime result, including joint
signs along the entire pure chain. Fix A, F and n as above.
Put \(K=\mathbb Q(\zeta_A)\), \(K_F=\mathbb Q(\zeta_F)\)
with compatible primitive roots. At a comparison prime p
require \(p=1+F\bmod 2F\), three nonsquare, orient
\(\zeta_F\mapsto x=3^{(p-1)/F}\) and use the preceding
definition of f. One can name \(R=x^n\) as a particular
odd power of the oriented A-th root by relabelling that
root. The comparison varies p while keeping the orders
fixed. The integer equality \(p=B^L+1\) is extra data.

Allow **any fixed finite Galois extension E over K whose
Sylow two-subgroups have nilpotency class at most c**,
\(1\le c\le n\).
Grant compatible Frobenius data there. One may include
\(K_F,\mu_{2F}\) and any fixed odd-order roots of unity
by compositum with abelian extensions. Also allow the
odd radical data from adjoining \(3^{1/w}\) for any fixed
odd w with \(\mu_w\subset E\), including the retained and
omitted side projections where defined. Exclude ramification.

For positive-density compatible conditions, one may even
fix the first c coefficients of \(f(1+U)\) in U, equivalently
\(f\bmod\Delta^c\). **Every word with these coefficients
then has equal relative density.** Consequently at the
literal orientation \(i=0\), all signs of widths \(k>c\)
are jointly uniform and independent in this comparison.
Indeed the sign functional at width k adds coefficients
whose index is divisible by k. On \(\Delta^{k'-1}\)
it equals one for \(k\ge k'\) and zero for \(k<k'\)
because the first \(k'\) coefficients are all ones.
For the dyadic widths \(k'>c\) these vectors lie in
\(\Delta^c V\) and give a triangular matrix.

For abelian data \(c=1\) and positive terminal sign this
gives
\[
 \Pr(v\ge t)=2^{1-t}\quad (1\le t\le n).
\]
For class c and all first c coefficients zero, replace
the exponent by \(c-t\) for \(c\le t\le n\). A nonzero
coefficient among the specified ones fixes v exactly.
These statements describe densities of comparison primes
only. They give no large-GFN probability estimate.

### Proof by iterated commutators

Define \(\epsilon_i=1-\zeta_F^{(1+A)^i}\). The
[odd-leaf independence proof](prime_norm_window_wheel_binomialsign.md#independent-prime-signs)
applies to this set, since it contains no pair related by
inversion modulo F. Each is a unit away from two. Thus
\[
 J=K_F(3^{1/F},\sqrt{\epsilon_i}:0\le i<n)
\]
has group \(C_F\times V\) over \(K_F\). Indeed three
is unramified in the cyclotomic field, so its radical
extension is cyclic of degree F by Eisenstein and Kummer
theory. Its unique quadratic subfield is disjoint from
the multiquadratic extension by valuations above three.
The sign word is precisely the Frobenius coordinate in V.

J is Galois over K. A lift of the generator
\(\zeta_F\mapsto\zeta_F^{1+A}\) cyclically permutes the
sign flips by conjugation. Its commutator with a sign flip
of vector u has vector \(\Delta u\) and fixes \(3^{1/F}\).
Iterating c times shows that \(\Delta^c V\) lies in the
\((c+1)\)-st lower central subgroup of \({\rm Gal}(J/K)\).
It therefore fixes \(J\cap E\). Indeed the latter's
group over K is a quotient of the two-group
\({\rm Gal}(J/K)\). As a two-group quotient of
\({\rm Gal}(E/K)\) it is an image of a Sylow two-subgroup,
so has class at most c. Every such flip extends over JE
fixing E.
The odd radical extension over E has odd degree, whereas
JE over E has degree a power of two. Thus the flip extends
fixing the extra odd data too.

Over \(K_F\) these extended flips are central, by restriction
to J and to the field of fixed data. Multiplication by a
flip bijects the prescribed Frobenius sets for the two
words, preserving conjugacy class sizes. Chebotarev gives
the asserted equality of densities. Degree-one primes
suffice. The condition that Frobenius on \(3^{1/F}\)
has ratio \(\zeta_F\) selects exactly one such prime of
\(K_F\) for each eligible rational p, by the specified
orientation. Thus this count also works over rational p.

The threshold is sharp. In the sign extension alone
omit \(3^{1/F}\) and quotient its group over K by
\(\Delta^c V\). The group is generated by the abelian
sign module and one lift of a cyclic generator. Its
successive commutator groups are the images of
\(\Delta V,\Delta^2 V,\ldots\). The quotient has class
at most c and its Frobenius over \(K_F\) reads exactly
the c specified coefficients. All widths \(k\le c\)
then follow by folding. Predicting even one sign at
width k throughout this comparison family therefore
requires class at least k within this model.

### Sharp degree threshold for fixed polynomial data

For any dyadic width \(k\ge2\), give the rule simultaneous
Frobenius information from the splitting fields of any
finite collection of fixed polynomials over K, **each of
degree below \(2k\)**. Allow the preceding abelian and odd
side data too. Every sign of width at least k is still
jointly free at the literal orientation on comparison
primes.

To see this, a polynomial of degree d contributes a
subgroup of \(S_d\). In the binary expansion of d write
each nonzero term as m. A product of Sylow two-subgroups
on the separate m-point blocks is Sylow in \(S_d\) since
\(v_2(d!)=\sum_m(m-1)\). Here \(m\le k\). In the
permutation representation on \(\mathbb F_2^m\) every
two-group triangularizes with ones on the diagonal.
There is a nonzero common fixed vector by counting orbits,
then induct on the quotient. Commutators in the unit
upper triangular group move nonzero off-diagonal entries
at least one diagonal farther away at each step. Thus
each block has class at most \(m-1\). Subgroups and
products preserve the upper bound \(k-1\), including the
compositum of all the splitting fields. Apply the preceding
theorem with \(c=k-1\).

With the full labelled action over the oriented \(K_F\),
degree \(2k\) suffices. Use the polynomial over K
\[
                  (1-X^2)^k-\zeta_A .
\]
Among its roots are the two square roots of
\(1-\zeta_F^{n/k}\). The chosen dyadic orientation identifies
the pair and Frobenius either exchanges or fixes it. This
is the desired bit. The threshold concerns fixed algebraic
Frobenius data over K. It does not bound the cost of using
coefficients depending on the actual numerical residue x,
or of directly computing a Jacobi sign after a long power.

## Checks and price

The [checker](gfn_lift_rank.py) used separate witnesses
for each prime dividing the known predecessor, verifying
Fermat and the full order component by a unit condition.
Every TF43 survivor had either such a certificate or a
failed Fermat equality. The small deterministic strong
test also agreed on certified primes within its range.
Euler and binary Jacobi signs, direct powers and norm
folds, CRT order checks and the two rank calculations
agreed in all fields.

| L | TF43 rows | Prime rows | Fresh inputs / survivors / primes | Fresh primes with v above one | Largest v |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 63 | 35 | 170 / 63 / 35 | 15 | 7 |
| 4 | 117 | 35 | 168 / 116 / 34 | 15 | 5 |
| 8 | 90 | 10 | 168 / 88 / 10 | 4 | 4 |
| 16 | 170 | 13 | 168 / 168 / 13 | 5 | 5 |

The exact 64-lift calculation gave \(v\le7\) on all 92
distinct primes. All widths at least 16 thus contribute
independent columns on each of these primes. The first
pair was positive at \(B=160,L=2,p=25601,v=3\) and
\(B=80,L=4,p=40960001,v=5\). For B=16 the full words
at L=2 and 4 gave \((n,v,\text{rank})=(64,1,5)\) and
\((8192,1,12)\). These two labels imply no bound at
larger L. Counting by the first appearance of each integer
removed six repeated inputs and one repeated prime row.

All twelve finite difference layers gave the predicted
images and equal multiplicities on every free sign path.
The separate comparison progression ended at 43,286,561.
All 128 even words appeared, with 18 to 45 occurrences
each. Valuations one through eight had counts
2,036, 1,031, 505, 262, 134, 70, 23 and 35. This finite
coverage check supplies no approximation guarantee for
other primes.

On the [physical schedule](gfn_order_remainders.md#a-deterministic-order-bound)
write \(D=WH\). At the checkpoint \(y=3^{H2^j}\) the
root for this sign is \(y^W\), requiring a separate W-th
power or a changed schedule. Binary powering costs
\(\lfloor\log_2 W\rfloor\) squares and
\({\rm popcount}(W)-1\) other products. The retained
side tests, Jacobi work and protected resumption must
also be priced. A height-six checkpoint (\(k=64\))
precedes the ordinary Euler exponent by just 29 plain
squares. Even removing those squares on all 1,562,424
jobs at [6.519932732 ms each](gfn_wave_shared.py) saves
only 3.4193 T4-days rounded up in that step component.
An earlier height would require new arithmetic for the
specific integer input. No screening or ranking rule
qualified, so take 0% savings and 1× against the
[matched campaign](gfn_skip_weave.md#campaign-sensitivity)
including proof and replay. The conditional totals remain
112,524.879600 and 113,642.206628 T4-years at nominal
and .99 density. No training, physical test or claim.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_lift_rank.py
~~~

Two passes used 1.38 M4 CPU seconds, 1.63 elapsed and
peak RSS 21,594,112 bytes. The second added the fresh
integer counts and the triangular support check.
