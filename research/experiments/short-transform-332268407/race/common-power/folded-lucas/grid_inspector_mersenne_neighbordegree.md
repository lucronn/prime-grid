# What the degree-one neighbor test catches

A deterministic prefilter takes all the degree-one coordinates in the
[neighbor sum](grid_inspector_mersenne_neighbors.md) and separately
checks its moment at index one. It rejects every composite Mersenne
number in the indicated prime-exponent range having **at most three
prime divisors counted with multiplicity**. It also rejects composites
with any number of prime divisors when every contributing subgroup
has size below \(2^{h-1}\).

On two auxiliary products of four primes the first quadratic
coordinate detects a discrepancy that every degree-one coordinate
misses. The larger example matches \(2^{1279}-1\) in its first 128
and last 451 bits and modulo all integers through 128. These examples
test which arithmetic assumptions a proof needs. Whether degree one
suffices on all actual Mersenne inputs remains open.

[Replay](grid_inspector_mersenne_neighbordegree.py) ·
[Earlier XOR of powers with a random multiplier](principal_mersenne_runs.md#crt-calculation)

## A word from the signed squares

Take a prime \(p\ge13\), \(M=2^p-1\), \(h=\lceil p/4\rceil\) and
\(K=2^h\). Write R for the [binary subset row](grid_inspector_mersenne_subset.md)
folded first at M then at K. For \(1\le k<h\) let
\[
 W_k=[Y^{2^k-1}]R(1+Y).
\]
The prefilter requires **all these bits to be one**. They are one
at a prime because the correctly folded row then equals \(X^{K-1}\).
For \(3\le k<h\) the earlier linear coefficients are
\(A_{2^{k-3}}=W_k+W_1\) over the binary field, and \(W_2=W_1\)
for the actual rows. The separate requirement \(W_1=1\)
preserves information that the differences discard.

For analysis, let \(\mathcal D\) contain each \(d=q^i\) with
\(q\equiv7\bmod8\) prime and \(1\le i\le v_q(M)\). All primes
dividing M are \(1\) or \(7\bmod8\). Thus the number of members
of \(\mathcal D\) is odd. The subgroup decomposition gives
\[
              W_k=\bigoplus_{d\in\mathcal D}\operatorname{bit}_k(d).
\]
Indeed the weight of address r is one exactly at
\(r=-1\bmod 2^k\) by Lucas' binomial rule. In the subgroup of
size d and step \(g=M/d\), the congruence \(ig=-1\bmod2^k\)
is equivalent to \(i=d\bmod2^k\). Exactly
\(\lfloor d/2^k\rfloor\) indices \(0\le i<d\) qualify. This also
explains \(W_2=W_1\). Including the known bit zero, the pass condition is
\[
                     \bigoplus_{d\in\mathcal D} d=-1\bmod K.       \tag{1}
\]
These subgroup sizes are used only in the proof.

The calculation needs just one running word. For each
\(1\le x\le(M-1)/2\), put \(r=x^2\bmod M\). Skip a zero residue.
Update the accumulator by

~~~python
even = r + (r & 1)
word ^= even ^ (even - 1)
~~~

The signed addresses are r and \(M-r\), of which only the odd
one can be minus one modulo \(2^k\). When r is odd its successor
is the displayed even integer. When r is even the odd member's
successor is \(2^p-r\), with the same trailing zero count as r.
The exclusive OR with the predecessor sets all bits through the
trailing zero count. Test the accumulator against \(K-2\) after
masking to bits 1 through \(h-1\). Implementations can retain only
the low h bits after identifying a nonzero full residue. The work
per pair includes the full modular square and operations on words
of up to h bits.

## Necessary conditions for a missed composite

For any nontrivial proper divisor d the
[quarter-length classification](../../cofactor/reuse/transfer/quarter.md#divisor-classification)
excludes \(d=\pm1\bmod K\). A composite M has at least two
distinct prime divisors by the [proper power exclusion](grid_inspector_mersenne_field.md).
Consequently each member of \(\mathcal D\) is proper.

* Bit \(h-1\) in (1) requires some \(d\ge K/2\). At most four
  distinct primes can have a full power that large when \(h>5\),
  since \((K/2)^5>2^p\).
* If just one prime q supplies all the members of \(\mathcal D\),
  let \(w=v_2(q+1)<h\). Every power of q is either \(2^w-1\)
  or 1 modulo \(2^{w+1}\), so the required bit w is missing.
  This applies to any multiplicity and any number of primes
  equal to one modulo eight.
* If all the contributing primes occur to the first power,
  let B be the largest and \(S=M/B\). In (1) put
  \(U=1+\bigoplus_{d\ne B}d\), adding one after taking the XOR.
  A survivor needs \(B=-U\bmod K\), hence \(US=1\bmod K\).
  At least two other contributors remain by the preceding point
  and odd cardinality. Their product exceeds one plus their sum,
  so \(U<S\). Therefore \(S>\sqrt K\) and
  \(K/2\le B<M/\sqrt K\).

Suppose now the total number of primes with multiplicity is at
most three. Only one or three terms can occur in \(\mathcal D\).
The only remaining repeated case has \(q,q^2,r\). Its bit one
is zero, since just q and r are seven modulo eight.

For three distinct contributors a, b, c, put
\(w=\min v_2(q+1)\) over these three primes. Since (1) requires
odd parity of bit w, **exactly two** have this minimum. The third
has larger depth, so \(w+1<h\). Write the three numbers as
\(-1+2^w z_i\). Their bits from position w onward are the bits
of \(z_i-1\). At position \(w+1\), condition (1) forces an odd
sum of the three bits in position one of \(z_i-1\). The three
low bits of \(z_i-1\) sum to one since just one \(z_i\) is even.
It follows that
\[
  \sum_i(z_i-1)=3\bmod4,\qquad
  \sum_i z_i=2\bmod4,\qquad
  abc=-1+2^{w+1}\bmod 2^{w+2}.
\]
This contradicts \(abc=M\). More generally if the same three
distinct primes are the only contributors, a survivor must have
\[
                       v_2(M/(abc)-1)=w+1 .
\]
This is a restriction on the omitted primes equal to one modulo
eight. It is attained by both auxiliary examples.

## Four-prime controls

The replay supplies four explicit distinct primes for each control
and checks their primality with FLINT. Each exceeds \(2^{76}\),
is one modulo \(2p\), and the four residues modulo 32 are
\(7,15,23,17\). The first three are the contributing primes.
For their product with the fourth, denoted N, the checks give

| p | h | Shared high bits with \(2^p-1\) | Shared low bits | Largest proper signed depth |
|---:|---:|---:|---:|---:|
| 521 | 131 | 24 | 166 | 5 |
| 1,279 | 320 | 128 | 451 | 8 |

The last column checks every nontrivial proper subproduct with
depth \(v_2(d-1)\) or \(v_2(d+1)\) according to its sign modulo
eight. Both products have p bits. The second also agrees modulo
all integers from 1 through 128. In each control the low h bits of
the third prime complement the XOR of the first two, making (1)
hold. This checks all the degree-one coordinates simultaneously.

The full three-subgroup row modulo \(X^{32}+1\) is small enough
to compute directly. For each d, insert the addresses \(iN/d\)
for \(0\le i<d\bmod64\), since two whole turns cancel. In both
examples \(A_1=A_2=0\) and **\(A_3=1\)**. The latter is a
quadratic interaction and only needs the moment at index 23 and
the moment at one. Thus the obstruction survives the size, residue,
trial-depth and signed-depth restrictions checked here. Applying
it to the exact Mersenne family would require further information
about the middle bits or other consequences of \(M+1=2^p\).

## Cost and checks

At both resolutions on each odd exponent from 9 through 21 the word
matched the corresponding power-of-two moments and all 14 prefilter
decisions matched FLINT. Composite exponents and 11 use the
[general depth bound](grid_inspector_mersenne_dyadic.md).
All 3,516 passing distinct residue triples tested at widths 4
through 10 also satisfied the signed product-depth identity.

| p | h | Word prefilter CPU ms | Earlier field stream CPU ms |
|---:|---:|---:|---:|
| 15 | 11 | 1.087 | 98.355 |
| 19 | 5 | 24.661 | 406.310 |

These are individual low-priority runs of two different tests.
The field stream used the conservative reduced degree caps three
and two. The word prefilter has a weaker rejection guarantee.
Both visit \(2^{p-1}-1\) addresses. Even the prefilter at \(p=19\)
cost about 19,500 times the [earlier Lucas–Lehmer timing](grid_inspector_mersenne_neighbors.md).
The exponent bound still dominates any saving in processing an
address.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_neighbordegree.py
~~~
