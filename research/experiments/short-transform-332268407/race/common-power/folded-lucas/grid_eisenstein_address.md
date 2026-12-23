# Locating up to two primes with 45 bits from ordinary gcds

For **7,703,481** positions surviving trial division through 150 million,
two adaptive readings of **23 and 22 bits** identify every prime if
there are at most two. Both readings use the same modular power.
The decoder requires no oriented Eisenstein gcd. It uses one additional
gcd on a subset chosen after the first reading.

The two readings encode one of **29,671,813,610,422** possible sets of
zero, one, or two hits. This exceeds \(2^{44}\) and is below \(2^{45}\).
Thus 45 bits is the minimum fixed-length answer for arbitrary hit sets
of those sizes on the entire selected population. The bound concerns
the information returned. Computing the readings at prize size remains
open.

[Replay](grid_eisenstein_address.py) · [Ordinary gcd proof](grid_eisenstein_wheel.md#construction-and-proof) · [Eight-byte oriented locator](grid_eisenstein_wheel.md#an-eight-byte-result-for-up-to-two-primes) · [What raw projections lose](grid_eisenstein_span.md)

## Assigning a distinct residue to each position

Use \(M=2^{25}\), \(H=2^{24}\), and the fixed wheel with
\(N_i=1+T a_i^2/d_i\), \(T=Z(Z+1)\). Here \(Z\bmod M=32190285\)
and \(T\bmod M=429174\). The odd denominators are invertible modulo M.
Each label has a tag \(x_i=N_i\bmod M\) congruent to 3 modulo 4.
Only 23 bits vary.

Take the [20,455,003 survivors](grid_eisenstein_150m.md). For each tag,
keep the position with largest a, breaking ties by largest b. This gives
7,703,483 different tags. Remove the two tags congruent to 3 modulo H
so the second reading can use zero for an empty result. Any subset
of the remaining 7,703,481 positions also works.

Two enumerations agreed on every chosen position. The first uses
the four rotations from \(x^2+3y^2\) and inverses by Newton iteration.
An independent C++ check sieved the wheel, used odd-coordinate
representations and rotations, and used Euler's theorem for inverses.
The replay also checks \(d_i(x_i-1)=T a_i^2\bmod M\) for every chosen
position. The table at index \(\lfloor x_i/4\rfloor\) stores
\(2^{16}\lfloor a_i/2\rfloor+\lfloor b_i/2\rfloor\) or zero when
unused. As little-endian 32-bit integers its SHA-256 is
`e817b2ec6d11f47ad74b562514f67a2fa2d926d6c0efd1b91c84e1cb7ee05818`.

## Why two readings suffice

Let L be the product of the chosen batch, \(E=A^2T/3\),
\(X=2^E\bmod L\) and \(Y=X^2+X+1\). For any subbatch with product
\(L'\mid L\), the same X works modulo \(L'\). Hence
\(\gcd(L',Y)\) is the product of its prime labels.

First obtain the 23-bit integer
\[
 u=\lfloor(\gcd(L,Y)\bmod M)/4\rfloor .
\]
The possible outcomes are an empty set if \(u=0\), a singleton
with tag \(t=4u+3\), or a pair with product \(g=4u+1\bmod M\).
For each tag x, the only possible partner is \(y=g/x\bmod M\).
Keep only pairs with distinct members present in the batch. These
pairs are disjoint since applying the partner rule twice returns x.

Select exactly one representative from each pair. They must have
distinct residues modulo H and avoid t.

1. Within each pair name the member with smaller residue modulo H
   first, breaking ties by its smaller full tag. Select that first
   member if it is below H. Otherwise select the other one.
2. If this rule selects t in its prospective pair, reverse the choice
   in every pair involving \(t\bmod H\).

The partner modulo H depends only on \(x\bmod H\). Each pair of
different reduced classes supports at most two full pairs, one for
each lift of the lower class. With two pairs the rule chooses opposite
classes. A single reduced class paired to itself supports at most one
pair of distinct lifts. Reversal preserves uniqueness in either case
and leaves the singleton outside the selection.

Let \(L'\) contain just the representatives. Read the 22-bit integer
\[
 v=\lfloor(\gcd(L',Y)\bmod H)/4\rfloor .
\]
A true pair has exactly one representative in the subbatch, with
nonzero code v. Look up its full tag x at v and take its partner
\(g/x\bmod M\). A zero v indicates that the original batch was empty
if \(u=0\), or had just the hit t otherwise. Each tag points to one
grid coordinate. With three or more primes a smaller answer may be
imitated, so any candidate returned needs a direct primality check.

## Verification and cost

The replay tested every zero-, one- and two-hit assignment on six
smaller tag spaces, including projected ties and singleton reversals.
There were 10,554 such assignments. It then evaluated actual powers
and gcds on 2,340 smaller batches. Independent FLINT decisions gave
1,796 empty batches, 514 singletons, and 30 pairs. All decoded exactly.

At full size the checks use supplied first readings. For each, the
replay verifies coverage and uniqueness on every feasible pair in the
selected population. The independent computation matched all four counts.

| First reading u | Feasible pairs and representatives |
|---:|---:|
| 0 | 3,537,280 |
| 30,030 | 3,537,207 |
| 1,414,213 | 3,536,979 |
| 8,388,607 | 3,537,209 |

The replay took 3.29 CPU seconds including table generation and the
reduced tests. It did not compute a full-size prime product.

For comparison, assume independent outcomes with the same
[illustrative probability](grid_eisenstein_150m.md#search-cost-and-the-limit-of-the-sieve-model)
\(p\simeq1.45614\cdot10^{-7}\) even after tag selection. With
\(o=p/(1-p)\), the modeled probability of exactly one or two hits in n
positions is \((1-p)^n(no+\binom n2 o^2)\). It first crosses 50% at
**5,421,779** and reaches 57.03% at 7,703,481. The independence and
rate assumptions lack validation at prize size. The counting lower
bound for the smaller batch is 44 bits.

At that modeled crossing the direct shared calculation requires
over **7,406 years** for dense writes alone at 320 GB/s. The
[traffic bound](grid_eisenstein_monomial.md#how-much-sharing-can-the-modulus-gain)
already applies to the initial power, before the two gcds and assembly
of the second product. A smaller answer gives no measured reduction
in this cost.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_address.py
~~~
