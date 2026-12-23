# Finite coefficient paths after the four high sections

## Protocol · 2026-12-20

Continue the [four-series calculation](prime_norm_window_high_sections.md)
with the actual binary sum of shifted high targets. Charge
the common multipliers and conversion of the input.
Reparametrize by \(x=R(1+R)^3=qA^8\), the series of
positive odd squares. Test two ways of reading the result.

* Fold an arbitrary number of trailing zero bits and
  three more bits into one section. Take one more step
  using two triangular-index children. Count the distinct
  child coefficients after all repeated requests and
  intermediate coincidences have canceled.
* Carry the triangular factor symbolically instead. At
  depth \(D\) predict that every residue of the input
  can still affect the requested finite coefficient when
  the highest index is above \(2D^4\) and separated
  from the others by this much. Use the theta recurrence
  only to bound the first nonzero index. Verify leading
  witnesses by independent finite polynomial multiplication.
  Price the result for the guarded shifts and the common
  event across all subsequent masks.

Require equality at every high coefficient from the
signed width-4,096 example at \(M=4\). Check the inverse
coordinate without a dense reversion by an explicit
binomial formula. Include zero, tagged rank and translate
panels, repeats and empty masks. Break the inverse
Jacobian, a child, the triangular parity and cancellation.
Check every odd exponent below \(8D\) and every residue
for dyadic \(2\le D\le32\) within 16,384 terms. Use
individual monomial injections at widths through 4,096
and dense miniature masks to seek counterexamples
when the gap is dropped. Reject a failed identity or
any ineffective control. Count leading witnesses
after summation, even for arbitrary source coefficients.
Do not infer costs for an implicit reader from the
degree of a full field representation.

Use one low-priority offline M4 thread, only miniature
exact arithmetic. No new candidate tests, training,
holdout, GPU or Colab.

### Exploratory follow-up after the first replay

For \(D=2,4,8,16,32\) the largest observed first hit
was \((D-1)(2D-1)/3\) each time. Test that prediction
at 64 and 128, identify the maximizing powers and
residues, and compare them with the series for the
inverse triangular unit. The main finite-support
estimate will use the proved pole bound independently
of whether this extrapolation works.

## Result

A single path consumes every trailing zero bit of a
high index and three more bits. The next step admits
two exact child series. Opening their triangular taps
still leaves more than \(2^{110730815}\) distinct
intermediate addresses per surviving target on the
guarded draw, except on an event of probability below
\(2^{-168}\). Carrying the triangular factor symbolically
gives a second test. Even after the complete mask is
summed, **every** input residue at depth \(2^{16038600}\)
has a witness inside the finite requested range on the
same event. This counts coefficients of a linear
functional on the transformed input. Special identities
between the actual inputs could still avoid reading them.

## A sparse path and its first two children

In the [four lanes](prime_norm_window_high_sections.md)
write \(i=8j+d,\ d=0,2,4,6\) and \(B_d(q)=G_d(R(q))\),
where \(G_d=Z^{9d+5}(1+R)^{2/3-d/2}Y_d\). Set
\[
 x=R(1+R)^3=qA(q)^8,\qquad
 A(q)=\sum_{n\ge0}q^{n(n+1)/2},\qquad
 C_d(x)=G_d(R(x)).
\]
Here \(R(x)\) uses the unique inverse branch with
constant zero. A coefficient of the new input can be
formed without a full inverse table. Since
\(dx/x=dR/(R(1+R))\), residue substitution gives
\[
 [x^n]C_d=[R^n]G_d(R)(1+R)^{-3n-1}.
\]
For \(2^b>n\), XOR \((G_d)_{n-a}\) over \(0\le a\le n\)
whose set bits are contained in \(-3n-1\bmod 2^b\).
The cost can grow linearly. For \(n=2^h\) the
exponent is \(2^h-1\) modulo \(2^{h+1}\), so there
are \(n\) terms.

For \(j=0\) take the constant directly. Otherwise put
\(L=2^{\nu_2(j)}\), \(j=L(8w+r)\) with \(r=1,3,5,7\).
Define \(W=\Lambda_{8L,Lr}C_d\), where a section
\(\Lambda_{B,c}\) sends coefficient \(Bk+c\) to \(k\).
Every power \(x^m\) has \(q\)-degrees divisible by
the two-part of \(m\) and congruent to \(m\) modulo
eight times that two-part. Thus only \(m=L(r+8k)\)
occurs, giving
\[
 [q^j]B_d=[q^w]A(q)^r W(x(q)).                              \tag{1}
\]
This step opens no square lists. It applies separately
to each group \((d,L,r)\) of surviving indices.

Keep one factor \(A\) and use \(W=W_0^2+xW_1^2\),
\(W_a=\Lambda_{2,a}W\). Define
\[
 V_a(q)=A(q)^{(r-1)/2+4a}W_a(x(q)),\qquad a=0,1.
\]
Equation (1) asks for \([q^w]A(V_0^2+qV_1^2)\).
For each triangular number \(T_n=n(n+1)/2\le w\)
take \(2u+a=w-T_n\). The contribution is the single
coefficient \([q^u]V_a\). This counts both children
with their original parity, including \(T_n=w\).

## Separation on the sampled panel

Use the [guarded panel](prime_norm_window_joint_sections.md)
including up to 56 quartets, four translates, 32,768
ranks and 256 shifts. There are fewer than \(2^{31}\)
slots. Write \(M=2^{110730962}, A_0=2M\),
\(K=A_0W_{\rm wheel}J\) and \(Q=W_{\rm wheel}J\),
with \(2^{48116051}<Q<2^{49116055}\). The high
index \(i=(t-t_0)/M\) is even. Increasing the free
uniform word \(z\) of one quartet by one increases
\(i\) by \(2Q\). The [draw](prime_norm_window_strips.md)
has over 172 million free bits.

The event \(2^{200}\mid j=\lfloor i/8\rfloor\) requires
\(i\bmod 2^{203}\) in \(0,2,4,6\). Its probability is
\(2^{-200}\) for each slot since \(Q\) is odd. For
two independent quartets, condition on the first and
on the wheel part of the second. A gap \(|i-i'|<Q\)
allows at most one free word. Within a single quartet
the rank and shift enter as \(2Q(k+A_0u)\) with
\(0\le k<32768,\ 0\le u<256\). Distinct values differ
by at least \(2Q\) and their span is below \(2^{159847028}\).
The translate step is \(2^{221461828}\). The probability
that any valuation or gap condition fails is therefore
at most \(2^{31-200}+2^{62-172000000}<2^{-168}\).
The event is simultaneous, before any choice of mask.

On the complement \(L\le2^{199}\), and within a
group \(w\)-gaps are at least \(Q/(64L)>2^{48115846}\).
The physical band gives \(j>2^{221461836}\), hence
\(2^{221461633}<w<2^{221461840}\).

For the same child address from two distinct targets,
\[
           (n-n')(n+n'+1)=2(w-w').
\]
The number of solutions is at most \(\tau(2|w-w'|)\),
because the sign of the first factor is fixed. The
[elementary bound](prime_norm_window_bilateral.md)
\(\tau(m)\le2^{16}m^{1/4}\) removes fewer than
\(2^{55365510}\) taps across all rivals of one target.
Already the indices \(0\le n<2^{110730816}\) fit
under \(w\). More than \(2^{110730815}\) addresses
are private per surviving target after merging equal
\((d,L,r,a,u)\) and canceling in the binary field.

## Keeping the triangular series implicit

Instead of listing the two children's coefficients,
split \(W\) symbolically into \(D\) residue classes,
with \(D\) a power of two. A monomial \(x^{a+Dk}\)
of \(W\), \(0\le a<D\), contributes the following
series to (1):
\[
       q^a A(q)^{r+8a}\,x(q^D)^k.                          \tag{2}
\]
To prove that a path is live **within the requested
finite prefix**, we need an upper bound on its first
hit, including cancellations in the power of \(A\).

### Finite first-hit lemma

For any odd positive \(e\) and residue \(s\bmod D\),
some coefficient of \(A^e\) in that residue is one
at an index below \(D^3/3\), for \(D\ge2\). Reduce
\(e\) to \(e_0=e\bmod D\). The removed power is a
unit in \(q^D\), so the first hit in each residue
is unchanged.

For \(D=2^{b}\) use the [theta recurrence](prime_norm_window_joint_sections.md)
over the rational field in \(x\). At level \(j=b+2\)
the \(D\) conjugates
\(Y_{j,a}=\sum_{m\equiv a\bmod 2^j}q^{m^2}\) for
odd \(a\) up to sign are integral over \(k[x]\).
Indeed \(Y_2=x,\ Y_1=0\) and
\[
 Y_j^2+Y_{j-1}Y_j=x^{2^{2j-3}}(Y_{j-1}+Y_{j-2})^2
\]
is monic. At any place above infinity, with pole
order of \(x\) normalized to one, each has pole
order at most \(p_D=(4D^2-1)/3\). Induct from
\(p_1=1\). A pole larger than \(D^2+p_{D/2}\)
would make \(Y_j^2\) the sole dominant term.

Let \(\Pi_{D,s}\) select the exponents \(s\bmod D\)
and keep their original indices. The series
\[
       Q_s=q^{e_0}(\Pi_{D,s}A^{e_0})^8
\]
is the part of \(x^{e_0}\) of residue \(e_0+8s\bmod8D\).
For each set bit of value \(h\) in \(e_0\), the factor
\(x^h\) requires only odd-square classes modulo
\(8D/h\), that is, the \(h\)-th powers of the lower
theta level for \(D/h\). Partition each such factor by
its residue and retain the products with the required
sum. Thus \(Q_s\) is integral and its pole order is at
most
\[
          \sum_{h\subset e_0,\ h\ {\rm a\ bit}} h\,p_{D/h}
                    <\frac{8D^2}{3}.
\]
The cyclic action multiplies each contributing odd
square by the same unit \(1+8i\bmod8D\). It sends
\(s\) to \(s+(e_0+8s)i\bmod D\) and permutes the
\(D\) pieces transitively. Since \(Q_0\) has a leading
term, all pieces are nonzero. Their product is a
nonzero polynomial in \(x\) of degree below \(8D^3/3\).
At \(q=0\) each piece has nonnegative order and \(x\)
has order one. Therefore the order of any piece,
\(e_0+8\min\{n:[q^n]\Pi_{D,s}A^{e_0}=1\}\), is at most
that degree. This proves the claimed finite bound.

### Witnesses after the entire mask is summed

Take \(D=2^{16038600}\). In each nonempty group let
\(w_*\) be the largest remaining index. For every
\(a<D\), let \(n_a\) be the first exponent of
\(q^a A^{r+8a}\) in residue \(w_*\bmod D\).
By the lemma \(n_a<D+D^3/3<2D^3\), below both
\(w_*\) and its gap to every other target in that
group. Take \(k=(w_*-n_a)/D\). The leading term
of \(x(q^D)^k\) in (2) gives a one at \(w_*\).
All later terms would require an earlier hit in the
same residue. Every lower target is below \(Dk\).
Thus the coefficient of \(W_{a+Dk}\) in the merged
functional is one. Distinct groups cannot merge these
source addresses because the two-part and odd residue
of \(L(r+8a+8Dk)\) recover \(L,r\) and the source
lane is \(d\).

This gives at least \(D\) distinct actual source
positions per group after all paths have been added,
even if the zero outputs of unrelated paths were free.
For arbitrary input words an exact point reader must
inspect each of these positions on its all-zero path,
since changing one would change the answer. The inputs
here have further structure from \(Z,U\) and the
common multiplier. The witness count is a cost for
expanding the functional or reading such inputs by point.

## Sharper candidate first-hit bound

At \(D=2,4,8,16,32,64,128\) the largest first hits
were \(1,7,35,155,651,2667,10795\). A general lower
example attains exactly \((D-1)(2D-1)/3\). Take
\(e=s=1/3\bmod D\). Since \(A^{1/3}\) is the Euler
product, removing a unit in \(q^D\) reduces the
problem to pentagonal exponents \((m^2-1)/24\)
with \(\gcd(m,6)=1\). The residue condition gives
\(m^2=9\bmod8D\), or \(m=\pm3\bmod4D\). The first
admissible positive root is \(4D-3\). This gives
the observed value for this family. The conjecture
that every other odd power and residue has an earlier
or equal hit is open.

## Replay and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_sparse_path.py
~~~

The [finite replay](prime_norm_window_sparse_path.py)
matched 508 folded indices and four constants against
signed enumeration. The 252 masked bits included 28
empty cases. The 9,560 raw requests left 4,166 after
merging, then 11,236 triangular taps left 8,082
distinct odd-multiplicity addresses. Omitting the
inverse Jacobian, reversing parity, dropping a child
and replacing XOR by set union changed 274, 176, 181
and 119 answers respectively. All 5,456 original
first hits and 248 direct monomial injections passed.
Removing the gap produced 8,207 canceled residue
paths in the tiny masks. The extension checked
another 10,240 first hits.

The initial, exploratory and extended M4 runs took
.58, .09 and .55 CPU seconds and .66, .11 and .57
wall seconds. Peak RSS was 24,559,616, 19,349,504
and 27,164,672 bytes respectively. No production
search, predictive data, training, inference, GPU
or cloud. Both explicit paths exceed the annual
\(2^{67}\)-bit transfer budget before paying for
\(G_d\), the inverse-coordinate inputs, mask generation
and decoding. The [23-answer calendar](prime_norm_window_zero.md)
allows 19,018,314.47 seconds after the stated reserve,
proof and independent replay, with the .500027405556
floor conditional on timely answers and Dirichlet
GRH. The [direct projection](prime_norm_window_reciprocal.md)
stays about 138,222 years for half odds on a T4 with
one concurrent M4 thread.

A further test should contract a whole residue block
of the actual \(C_d\) against its coefficient weights
using the binomial inverse above. Count which inputs
of \(G_d\), or ultimately \(H\), survive the combined
operation. Private addresses in \(C_d\) alone do
not settle this.
