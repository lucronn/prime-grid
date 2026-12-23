# Packing 41 short twists into one ordinary coefficient

A single **64-bit ordinary Lambert coefficient** suffices for a
one-sided screen. Under quadratic GRH the chance that any composite
passes in the fixed list of 4,798,662 labels is below
\(2.184\cdot10^{-6}\) over the fresh draws. This includes all
multiplicities of prime factors. Every prime passes. Each periodic
weight uses one auxiliary prime of at most 96 bits. An unconditional
variant below uses longer twists.

A fresh local calculation found **six more composites** and determined
111 individual ordinary coefficients exactly zero at the prize
exponent. The six exclusions came from the factor scan. The packed
calculation was tested end to end at small exponents. Evaluating it
quickly without known factors at prize size remains open.
[Code and replay](proth_eta_shift_extract.py)

## Six new exclusions

The input is \(n_t=1+(2+3t)2^m\), \(m=332192807\),
\(0\le t<2^{26}\), so \(n_t\equiv17\bmod24\) and \(n_t<2^{m+28}\).
Start with the [4,798,668 eligible labels](proth_eta_artin.md).
A segmented sieve in \(17180262912<q\le17180787200\) found
22,108 primes. Solving
\(t\equiv(-2^{-m}-2)3^{-1}\bmod q\) gave 97 raw hits, six eligible
hits and zero special hits. An independent enumeration with FLINT
primality and positive powers gave exactly the same 97 pairs.
For each of the six, trial division verified primality of \(q\),
and positive powering modulo \(q^2\) verified \(q\parallel n_t\).

| Label \(t\) | Prime divisor \(q\) | Rows proved zero out of 41 |
|---:|---:|---:|
| 965,696 | 17,180,267,969 | 19 |
| 10,524,728 | 17,180,324,243 | 26 |
| 44,366,264 | 17,180,396,921 | 17 |
| 39,998,770 | 17,180,493,691 | 13 |
| 11,346,310 | 17,180,611,913 | 16 |
| 41,525,033 | 17,180,757,029 | 20 |

The counts are **4,798,662 eligible**, **440 unresolved special**
and **62,309,762 proven composite**. The all-primes cutoff is
17,180,787,200. The function shift_mask() replays the six exclusions
on the preceding verified mask. The SHA-256 of the resulting
low-bit-first bytes is
47ebeffb4822061efe1d6e7c6a34a7597ce3c393ffd49bd6e93b606fd73c826f.

## One coefficient and one carry per row

Independently sample 41 primes \(B_i<2^{96}\) by the
[smoothed prime distribution](twist_all.md), sharing the draws
across all labels. The [earlier short test](proth_eta_short.md)
used a squarefree mask. Here every divisor is retained with the
ordinary character weight from the [shifted test](proth_eta_shifted.md).
Reject any nonunit \(B_i\) by a short modular calculation. Since
\(B_i<n\), this preserves all primes. Write
\[
 D_B(n)=\sum_{\substack{d\mid n\\ (3/d)=1}}(-B/d),
 \qquad T=2^{41}-1.
\]
Keep only residue \(T\) modulo \(2^{64}\) at index \(n\) of
\[
 \sum_{\substack{d\ge1\ {\rm odd}\\ (3/d)=1}}
 \left(\sum_{i=0}^{40}2^i(-B_i/d)\right)\frac{x^d}{1-x^d}.
\]
This coefficient is \(\sum_i2^iD_{B_i}(n)\). Each prime contributes
only the divisor 1 per row. The row weight is periodic with period
dividing \(12B_i\) by reciprocity. The deterministic replay uses
Random(4124096) and 41 distinct primes. The common period
\(12\prod_i B_i\) has 3,899 bits, and the packed implementation
requires no table of that length.

## A single hidden quadratic sign controls the first variable bit

Let \(n=\prod q^{e_q}\), \(z_q=(3/q)\), \(w_q=(-B/q)\).
The number of odd exponents is positive since \((3/n)=-1\).
There are no proper prime powers in this family. Squares fail
modulo 3 and odd exponents greater than one would force
\(q\equiv1\bmod2^m\) by the odd geometric quotient of \(q^e-1\),
impossible since \(q\le\sqrt n<2^m\).

For a unit twist each summand is odd and exactly half the divisors
have \((3/d)=1\) under \(d\mapsto n/d\). Hence
\(D_B(n)\equiv\tau(n)/2\bmod2\). If at least two exponents are odd,
every \(D_B\) is even and the packed test fails deterministically.

Suppose the sole odd exponent is \(a=e_p\). Then \(z_p=-1\). Put
\(A=(a+1)/2\) and, for every other prime, let
\(v_q=w_q w_p^{[z_q=-1]}\). The exact integer expression is
\[
 D_B(n)= A \prod_{q\ne p}\big(1+e_q[v_q=1]\big).
\]
Indeed twice the sum is the sum of two Euler products, using
\(w\) and \(wz\) respectively. Only the one with positive sign
at \(p\) remains. At each even exponent a positive local sign
contributes \(e_q+1\) and a negative one contributes 1.

For a composite the set of even exponents is nonempty. Set
\[
 h=\min_{q\ne p}\nu_2(e_q),\qquad
 U=\{q\ne p:\nu_2(e_q)=h\}.
\]
Every surviving prime factor exceeds \(2^{34}\), so
\(e_q<(m+28)/34<2^{24}\) and \(1\le h\le23\). Modulo \(2^h\)
all rows equal \(A\). Their packed sum has odd total weight \(T\),
so a pass requires \(A=1\bmod2^h\). Now
\[
 \frac{D_B(n)-1}{2^h}\equiv
  \frac{A-1}{2^h}+\sum_{q\in U}[v_q=1]\pmod2 .
\]
The parity of this last sum is determined by
\[
 (-1)^{\sum[v_q=1]}=(-1)^{|U|}(-B/d_*),\qquad
 d_*=\prod_{q\in U}q\ \cdot
 p^{(\sum_{q\in U}[z_q=-1])\bmod2}.
\]
Here \(d_*>1\) is a fixed squarefree divisor of \(n\). Thus the
bit is a fixed sign times the nonprincipal quadratic character
\(B\mapsto(B/d_*)\), with signs encoding the two bit values.
No independence among signs at different prime factors is needed.

For independent draws with absolute character bias at most
\(\epsilon\) on units, any specified bit has probability at most
\((1+\epsilon)/2\). After dividing the overall difference by
\(2^h\), inspect bits 0 through 40 in order. Given earlier draws,
bit \(i\) depends on the earlier carry and the new low bit of
\((D_{B_i}-1)/2^h\). Later rows vanish there. A pass therefore
requires 41 successive prescribed bits. This argument uses
\(h+41\le64\). Conditioning on units at a fixed label retains
independence of the draws. A nonunit can only reject.

With quadratic GRH the smoothed 96-bit estimate gives
\(\epsilon<0.000012392\). The union bound is
\[
 4798662 \left(\frac{1+\epsilon}{2}\right)^{41}
 < 2.184\cdot10^{-6}.
\]
This is the probability of at least one false survivor for a fixed
population, independent of any prime-density model.

For an unconditional alternative draw independent uniform
\(1\le B_i\le X=2^{166096527}\). They too are smaller than every
label. For the primitive character modulo \(d_*\), Fourier inversion
with Gauss sums gives
\(\left|\sum_{b=1}^X(b/d_*)\right|\le\sqrt{d_*}(1+\log d_*)\):
bound the geometric sum at frequency \(j\ne0\) by
\(d_*/(2\min(j,d_*-j))\) and sum. Since
\(\sqrt{d_*}<2^{166096418}\) and \(1+\log d_*<2^{28}\),
the normalized bound is below \(2^{-80}\).
Here the event of a required sign **and** a unit is bounded by
\((1+2^{-80})/2\) directly, counting all \(X\) choices. The
whole-list risk is below \(2.183\cdot10^{-6}\).

## Explicit extraction on small divisors

Write \(s_i=(-B_i/n)=(n/B_i)\) for the short prime version and
\(R_i=-B_i\) if \(s_i=+1\), \(R_i=-3B_i\) otherwise. Then
\[
 D_{B_i}(n)=\sum_{\substack{d\mid n\\d<\sqrt n}}(R_i/d)
           =\tfrac12\sum_{d\mid n}(R_i/d).
\]
For a small divisor with \((3/d)=-1\), its complementary divisor
is used in the original sum and introduces the extra factor
\(s_i\). The second equality follows from \((R_i/n)=1\).
In particular a verified \(q\parallel n\) with \((R_i/q)=-1\)
forces a zero coefficient by its Euler factor. This gave the 111
zeros in the table, each checked again by Euler's criterion.
The argument uses only short modular powers for \(n\bmod B_i\)
and \(n\bmod q^2\). One exact zero also forces every row even by
the common parity formula, hence rejects the packed value.

For a label store the 41-bit mask \(M\) of negative \(s_i\). For
each small divisor store \(V\) with bit \(i\) marking negative
\((-B_i/d)\). The contribution of the divisor to the whole word is
\(T-2V\) if \((3/d)=1\) or \(T-2(V\mathbin{\rm XOR} M)\) otherwise.
The replay visits each possible divisor coprime to 6 once, finds
the arithmetic progression of labels by the inverse formula above
and constructs \(V\) only when needed. At \(m=13\) and 512 labels
it used 414 masks and 1,104 packed additions beyond the unit divisor.
It agreed with independent direct enumeration of all 41 ordinary
sums per input, retaining the 94 primes and rejecting all composites,
including 47 inputs with repeated prime factors.

At the prize exponent direct enumeration still ranges up to
\(2^{166096418}\). The packed word reduces the per-divisor work
after mask generation. The periodic representation still needs a
fast way to locate or aggregate the contributing divisors.

## Exact parity via dilations

Let \(D_B^\sharp\) restrict \(D_B\) to squarefree divisors. For a unit,
\[
 D_B(n)=\sum_{r^2\mid n}D_B^\sharp(n/r^2),\qquad
 D_B^\sharp(n)=\sum_{r^2\mid n}\mu(r)D_B(n/r^2).
\]
The first identity decomposes each divisor uniquely into a square
times a squarefree integer. Squares contribute sign 1. The second
is Möbius inversion. Modulo two, the masked result is the parity
of \(2^{\omega(n)-1}\) since \((3/n)=-1\). It therefore gives
the exact prime bit on this family.

Equivalently use the [power-of-two dilations](proth_divisor_dilation.md).
Beginning with ordinary parity, for \(j=1,\ldots,23\) replace the
current function \(F(n)\) by
\(\bigoplus_{r^{2^j}\mid n}F(n/r^{2^j})\). For each prime the formal
local product over \(\mathbf F_2\) is
\[
 \prod_{j=1}^{23}(1-x^{2^j})^{-1}
       =\frac{1-x^2}{1-x^{2^{24}}}.
\]
At exponents below \(2^{24}\) this gives exactly the squarefree
square correction. The two original divisor variables and these
23 extra variables suffice, leaving the cost of evaluating the
convolution at large indices.

A dense ordinary series on 512 indices \(24j+17\) gave 26 extra
composite parity hits. Dilation left only \(17^3\), a proper power
outside the family. The replay also checks 9,384 local sign cases
at all 23 possible levels and 768 four-row carry configurations.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_shift_extract.py
~~~
