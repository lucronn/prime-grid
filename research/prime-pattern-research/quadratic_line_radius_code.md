# Recovering two odd slopes from one twisted coefficient

## Protocol · 2026-12-18

Use the complete [radius batches](quadratic_line_radius.md) of
8,192 positive odd slopes. Predict that the one field element
obtained by replacing the last factor with
\(\Delta(\alpha q^{2Z^2})\) identifies every support of size at
most two. Test whether three distinct marks can imitate a
singleton, whether they can imitate a pair and whether an extra
parity bit prevents all wrong reports. Test the policy that
prefers any apparent singleton to the first apparent pair.

* Check the field modulus and the order-65,537 element. Compare
  the recurrence with an independent binary implementation and
  the triangular-index twist. Check the entire tag list, including
  a collision beyond the allowed radius. Prove the decoder by
  conjugation and solve the resulting binary linear equation.
* Exhaust all subsets of the first ten addresses and check pair
  uniqueness independently on the first 128. Look for false pairs
  by fixing the first two addresses and varying the third. Check
  the induced four- and five-mark collisions. Compare the twisted
  product with direct positive theta points at \(k=2,3,4\),
  \(L=1,7\), odd multipliers through 11 and all nonempty lists.
* Time one field setup, 8,192 tags, and 1,024 full pair decodes.
  Price one second of the setup reserve for all recovery if this
  replay fits. Charge the coefficient acquisition separately.
  Use one low-priority thread, no target powers, GPU, cloud or
  new predictive holdouts.

## One ordinary twist

Write \(Q=2^{16}\), and work in the polynomial basis
\[
 F=\mathbb F_2[B]/(B^{32}+B^{22}+B^2+B+1),\qquad
 \alpha=B^{Q-1}=\mathtt{0x1d984571}.
\]
The [replay](quadratic_line_radius_code.py) checks
\(B^{2^{32}}=B\) and coprimality of the modulus with
\(B^{2^{16}}+B\), the full Rabin test here. It verifies
\(Q+1=65537\) is prime by trial division and
\(\alpha\ne1,\ \alpha^{Q+1}=1\). Thus the powers of
\(\alpha\) form the norm-one subgroup for \(F/\mathbb F_Q\).

Use \(\Delta(q)=\sum_{t>0,\ t\ \mathrm{odd}} q^{t^2}\)
in characteristic two. Let \(C\) be the set of indices
\(c\) with odd ordinary mark at \(t=2c+1\), including any
composite marks. The full positive radius gives
\[
 [q^{A^2}]\Delta(q)^9\Delta(\alpha q^{2Z^2})
    =\sum_{c\in C}z_c,\qquad
 z_c=\alpha^{(2c+1)^2}
    =\alpha\big(\alpha^{T_c}\big)^8,\qquad T_c=c(c+1)/2 .
\]
Indeed \(\Delta^9=\Delta(q)\Delta(q^8)\) supplies positive
odd \(x,y\) with exponent \(x^2+8y^2\). The last twist gives
the triangular-weight answer followed by a fixed invertible
binary linear map. The tag difference in exponents is
\(4(c-d)(c+d+1)\), nonzero modulo 65537 for distinct
\(0\le c,d<8192\). Extending the radius without checking
this condition can fail. Indices 32767 and 32769 collide.

Apply the twist **inside the last factor**. A common
substitution \(q\mapsto\gamma q\) would scale a whole
coefficient by \(\gamma^{A^2}\). Even moving this twist
to the first factor would require
\(\gamma^{2Z^2}=\alpha\) or its inverse. The wheel includes
65537, so every such power in \(F^\times\) has order dividing
\(Q-1\).

## Algebraic decoding

Zero gives the empty report and a tag gives its single
address. For distinct tags \(a,b\), write \(s=a+b\).
Conjugation gives
\[
 s^Q=a^{-1}+b^{-1}=\frac{s}{ab},
 \qquad ab=s/s^Q.
\]
Thus the sum identifies the unordered pair by its quadratic
polynomial. A pair sum cannot itself be norm one. Otherwise
\(1=ss^Q=a/b+b/a\), making \(a/b\) a nontrivial cube root
of unity in a group of order 65537. The pair sum is also
nonzero. These facts prove exact identification for every
support of size zero, one or two. There are 33,558,529 such
supports, requiring at least 26 bits for lossless recovery.

For any other nonzero word solve
\[
 u^2+u=(ss^Q)^{-1}.
\]
The right side lies in \(\mathbb F_Q\). Either root in an
algebraic closure is carried to itself or to the other root
by the \(Q\)-power map, so both lie in \(F\). The binary map
\(u\mapsto u^2+u\) has kernel \(\{0,1\}\). Precompute
31 elimination pivots and their preimages, omitting basis
element one. Recover either root and look up \(su\) and
\(su+s\). Accept only if both occur in the active table.
This rejects sums corresponding to unlisted roots.

Three distinct marks cannot sum to zero, since a pair would
equal a singleton. They cannot imitate a singleton either.
An address in common would leave two equal tags, and four
distinct addresses would give two different pairs with the
same sum.

## Wrong reports and the extra parity bit

All addresses here are zero based. In the stated field
\[
 z_0+z_1+z_{50}=z_{5071}+z_{5492}=\mathtt{0xc1033d3c}.
\]
Thus a triple **can** imitate a pair. Adding address 5071
to the triple gives an apparent singleton at 5492. Adding
both addresses gives a nonempty support with zero word.
When only 32 bits are available, keep the first apparent
pair as a fallback, and prefer any singleton across all
batches. The example makes a policy that immediately
selects the first reported pair vulnerable to triples.

An extra bit from the untwisted coefficient checks the
parity of the decoded size, so triples produce no accepted
report. Even with this 33-bit answer,
\[
 \{50,5071,5492,169\}\quad\text{and}\quad\{4849,7222\}
\]
give the same word and parity. A decoder report chooses an
address for the rigorous base-two test and independent
replay. The [radius analysis](quadratic_line_radius.md)
charges multiplicities and composite marks separately.

## A shorter answer using Hasse coefficients

A 27-bit alternative uses \(T_c\bmod 8192\). These residues
permute the addresses. For distinct indices exactly one of
\(c-d,c+d+1\) is even, and the even factor is nonzero of
absolute value less than \(2^{14}\). Their product divided
by two cannot vanish modulo \(2^{13}\). Interpret the
13 residue bits in a fixed basis of \(\mathbb F_{2^{13}}\)
as \(x\), and sum \((1,x,x^3)\) in characteristic two.
For a pair the second component \(s\ne0\) and the third
component \(h\) give product \((h+s^3)/s\). Parity resolves
the singleton and the empty case, including the address
with \(x=0\). The pair uniqueness argument also excludes
false singleton reports from triples.

To obtain these bits from the last factor, replace
\(\alpha\) by \(1+v\). The coefficient of \(v^{2^{i+3}}\)
in \((1+v)^{t^2}\) gives bit \(i\) of \(T_c\) by Lucas'
theorem. Since \(x^3=x\,x^2\) and squaring is binary
linear, products of two different bits use the sums of
the corresponding two orders. Directly obtaining this
answer needs up to \(1+13+\binom{13}{2}=92\) selected
coefficients, including the constant. This comparison is
algebraic. The one-twist replay prices the 32-bit decoder.

## Recovery price and control results

Generate the list from \(z_0=\alpha\). Start the ratio
at \(\alpha^8\) and multiply it by \(\alpha^8\) after
each step except the last. After finding the initial ratio,
the list needs 8,191 field products for the tags and 8,190
for the ratios. The basis takes 31 squares and binary row
reductions. A full pair attempt costs 16 squares for
conjugation, two further field products, one inverse, at
most 31 pivot XOR steps and three table lookups. A sorted
representation using 64 bits per tag and address together
takes 65,536 bytes, plus 248 bytes for pairs of 32-bit
pivot words. The Python replay uses a dictionary.

The 1,024 coded outputs total 4,096 bytes. A streaming
singleton-first search can retain the seed and address for
the first pair while generating the current batch. The
extra seed occupies 10,286,591 bytes at 82,292,722 bits.
Exactly one selected slot proceeds to the independent
proof budget. There is no training or ranking step.

Run [the program](quadratic_line_radius_code.py) with the
[one-thread command](quadratic_line_supply.md). On the M4,
field checks, basis and tag setup took .045605 CPU seconds.
Decoding 1,024 supplied pair reports took .044759 CPU
seconds, for .090364 seconds together. Allow one second
inside the existing setup reserve. This measurement excludes
seed generation, obtaining every twisted coefficient, and
proving and reproducing a selected prime. The cost of
obtaining the coefficient remains open.

The replay found all 8,192 tags distinct. Independent
shift-and-reduce powers agreed at 66 indices. A direct
table checked 8,128 pairs on the first 128 addresses.
All 1,024 subsets of the first ten addresses included
56 within capacity and 120 triples. Six supports above
capacity produced reports against the full address table.
Positive theta products matched independent point counting
on all 42 labels in 18 miniature batches, including 16
within capacity and nine nonzero answers. The full run
used .25 CPU seconds, .27 wall seconds and 35,454,976
bytes peak RSS.
