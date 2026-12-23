# Summing the high blocks of the guarded coefficient

## Protocol · 2026-12-20

Use the [25-bit field packet](prime_norm_half_lottery_euler.md)
with the same two random words, the same 835,582 guards and
the full inverse \(c\) modulo \(F\). Carry out the proposed
summation over high Taylor degrees analytically. Compare
the high block pairs still permitted by that summation with
the pairs that have a nonzero low contraction. Require the
last block, low carry, cyclic overflow and the full field
weight. Verify the role of the low cancellation in the
middle diagonal. Price the number of actual surviving
blocks and any procedure enumerating the permitted pairs.

Two prime-researchers suggest testing exact but unqueried
translates \(E+C\lambda t\) by bounding the extra room in
the product of the distinct guard primes. Try \(0\le t<2^{80000}\),
retaining only the prescribed core columns. Test a stronger
filter which checks the high block, low carry and every low
sum bit except bits 40,000 through 79,999 above the \(B\)
place. Use multiples of \(2^{40000}\) as virtual rows. Aim
for at least \(2^{39985}\) different block pairs passing
that filter which give zero after the exact contraction,
with probability above .998 on the original law. Try also
any predetermined subset of 512 bit positions among the
79,990 unused places. Compare the estimated true output
with the previous signed-divisor mean. The unused rows
are witnesses only. Give no credit for discovering primes
at the extra positions.

* Use the exact Ramanujan sum for two columns across a
  fixed row gap after the frozen second count and a second
  regrouping by first-label class. Check the sign at equal
  residues, all endpoints, a shared prime of the wheel,
  and the mean correction against an independent count
  on \(5,7,11,35,55,77,385\). Test widths 1 through 20
  and shifts zero through thirteen. Require a relative
  variance below .00036 and compute a lower count at
  half the mean. Check the elementary prime product
  bound, GRH error margins, spacing at the squared
  guards, the fourth-divisor-moment estimate for endpoint
  collisions and the case of a repeated unary parameter.
* For \(F=32,64,128,256\), split into four or eight
  equal high blocks. Use \(B=1,2\) and 2, 4 or 8 rows
  with \(BR\le U=F/\#\text{blocks}\). Test every pair
  of monomials against the complete Taylor contraction,
  the high-summed rule and the ordinary wrapped selection.
  Include nonzero corner and carry errors and an error
  from discarding the second term of the middle diagonal.
  Check the full weighted product on the two signed
  quadratic lists through \(3F\), odd multipliers
  1, 3, 5 and 7, two shifts and a degree-four field.
  Include nonzero aliases in this algebraic test.
  Verify the effect of partial low filters and show
  actual cancellation in a block containing repeated
  full hits. For miniature intervals, compare the
  number of different productive blocks to the count
  of matching representations minus the repeated-key
  correction. Reject on an exact discrepancy. Use no
  accelerator, production search or fitted extrapolation.

### Additions before running

Use the same arbitrary fixed prefix of up to eleven million
low anchor bits as in the earlier mean. Seek an exact split
of the right unary into **two** parts with different opposite
translations so that the carry never occurs on either
part. Test bounding the probability of any needed event on
the thinner part by restricting both low keys, separately
for true and spurious matches. In particular, can a single
ordinary lower coefficient at the complementary high
diagonal suffice after dropping the final right band?
Treat any ignored term as a charged error.

Check a second moment for representation counts themselves
alongside the conditional prime test. The prime-researcher
suggests using the full odd prime powers in the slot-gap
modulus and a Ramanujan weight with denominator \(d\).
Compare the local expected divisibility sum and the
Ramanujan multiplier for powers through four of 5, 7
and 11. Test the complete shifted correlation at moduli
5, 7, 25, 35, 49, 55 and 125. Include a wrong radical-only
control. Require a relative variance below .00030, uniformly
over all such fixed prefixes. Use elementary character
sums for this part conditional on the prescribed guard list.

### Sharper prime panel after the first checks

All registered small controls passed. Also test using
only 96 free positions, giving a bound in the prime
model by charging an entire row of prime indicators
against its first moment. Exclude zero from every
witness panel in the final calculation. Recheck the
same-row character second moment, including a full
power of a shared prime and an explicitly translated
fourth column. Check incomplete prime fields against
the local formula on both sides of an extra factor
already present in the anchor step. Verify that more
than \(2^{83}\) spurious block pairs are guaranteed
on the high-probability event with 96 missing bits.

## Results

The high Taylor sum reduces to complementary pairs of
**ordinary source blocks**, with at most two translations.
All but the first translation can be omitted with a
quantified loss. The expected number of nonzero block
answers differs from the expected number of actual
representations by less than \(2^{-754000}\) per packet.
Finding them by matching only a subset of the low bits
has a severe cost. Even if just 96 specified bits are
ignored in the range below, over \(2^{83}\) pairs can
pass every retained check and have zero exact answer.

### High contraction

Use the [guarded affine sampler](prime_norm_half_lottery_euler.md)
in its 25-bit version. Write \(k=166096420,\ U=2^k\),
\(F=2^{2k-59}=UH_0,\ R=1024,\ B=2^{110730997}\),
\(w=U-1-B(R-1)\). For each point take the two ordinary
exponents modulo \(F\) of
\[
    X=F-1+c(f-E),\qquad Y=cg,\qquad c=-(G\lambda)^{-1}\bmod F .
\]
Use representatives \(X=Uj+x,\ Y=Ul+y\) with
\(0\le x,y<U\). The weights are the original
\(\tau^{f-E},\tau^g\) in the product algebra. For each
raw high index \(j\) let \(A_j(z)\) sum the left weights
times \((1+z)^x\), and likewise let \(D_l(z)\) use \(y\)
on the right. Take the low products as ordinary polynomials.
Then the exact joint answer is
\[
 [z^w]\sum_{j+l=H_0-1} A_j D_l+
 [z^{U+w}]\sum_{j+l\in\{H_0-2,H_0-1,2H_0-2\}} A_j D_l .
                                                               \tag{1}
\]
Indeed the input high indices contribute
\((1+z^U)^{j+l}\). For the first sum the required
binomial index is \(H_0-1\), for the second \(H_0-2\).
Lucas gives the displayed choices including the corner.
The first and second sums both include \(H_0-1\).
There a high low-degree term cancels twice.
Equivalently, the combined test is
\[
 \begin{array}{ll}
 j+l=H_0-1 &: x+y=U-1-Bt,\\
 j+l\in\{H_0-2,2H_0-2\} &: x+y=2U-1-Bt
 \end{array}
 \qquad(0\le t<R).
\]
This is also the direct congruence
\(X+Y=F-1-Bt\bmod F\). It accounts for every individual
weight, including any cancellation in the same pair
of blocks. It says nothing about vanishing of individual
high Taylor output coefficients before summing.

**Exact removal of the carry.** Partition the right
input by the low key \(y\) at \(w+1\). On the lower part
use only the first term of (1). On the other subtract
\(w+1\) from \(Y\), adding it to \(X\), with both
exponents reduced modulo \(F\). Keep the weights. Since
\(U\le2(w+1)\) at physical size, the new low right key
is again at most \(w\). Thus \(x+y\le U-1+w\),
ruling out the second term on both parts. The small
tests use further bands of length \(w+1\) when necessary.
Both corrected sums are on one high diagonal.

### Physical and extended rows

Work on a single packet, optionally fixing any prefix
of \(p\le 11000000\) low bits of the uniform anchor
\(a<K=2^{178011516}\). The independent slope is
\(\lambda=\lambda_0+2Pb,\ P=2^{25}-1,\ 0\le b<J=K/2^{36}\).
Use \(M=96C,\ C=BG\), and the same degree origin
\(E=E_0+Ca\). Let \(s=835582\) be the number of
different inert primes whose squares form \(G\). They
are spaced at least six apart. Therefore
\[
       G\le 2^{52s}\exp(-6s(s-1)/2^{26})<2^{52s-90000}.
\]
This uses \(\log(1-x)\le-x\) on each factor. Even for
\(0\le t<2^{80000}\) the enlarged origins
\(E+C\lambda t\) stay in \([E_*,E_*+F/8)\), including
the original rounding. All columns \(0\le i<n=32767\)
fit the original **common** clip. The guards still apply
and every label is a unit at \(M\). The labels are distinct
because the change between any two origins is less
than \(F\). Use these rows as witnesses for the same
products. Only \(t<R\) enters the search.

A match at any such row gives \(X+Y=F-1-Bt\bmod F\),
with \(Bt<U\). On a carry the right key must satisfy
\(y\ge U-B2^{80000}\). For fixed \(b\) the right keys
are independent of \(a\) and distinct modulo \(U\)
by the [unary difference proof](prime_norm_half_lottery_euler.md).
There are at most \(B2^{80000}\) such right terms and
at most \(U/B\) left choices for each, since the left
degree is fixed modulo \(B\). Each pair and label fix
at most one anchor. The union bound over fewer than
\(2^{80015}\) labels is
\[
 \frac{U 2^{160015}}{K/2^p}\le 2^{-755081}.
\]
This even bounds the expected number of such matches.
For the actual packet the same calculation applies
to the thin part even when there is no carry. It also
bounds a spurious term on the middle diagonal from
keeping only \([z^w]\) on the full lists. In that case
\(X+Y=U-1-Bt\bmod F\), again fixing the left degree
modulo \(B\) and at most one \(a\) since \(K<F/B\)
and \(G\) is odd. The exact two-part rule avoids
both exceptions without a probabilistic assumption.

### Distinct source blocks on the actual law

Count ordered pairs of different matching points,
including different representations at the same label,
over the entire extended panel. Suppose they share the
left high key. Write
\[
 d_1=\Delta f,\quad d_2=\Delta g,\qquad
 d_1+d_2=C\lambda\Delta t+F\Delta i .
\]
The first modular difference \(cd_1\bmod F\) lies
within \(U\) of zero, so \(cd_2\bmod F\) lies within
\(2U\) of zero as well. A nonzero difference cannot
have zero residue by the distinct low keys. The same
bounds hold with sides interchanged for a shared
right key.

Fix two labels. If both differences are nonzero, the
number of parameter pairs for specified differences
is at most \(64\tau(|d_1|)\tau(|d_2|)\). At fixed \(b\)
either difference determines the other. Bound the product
by half the sum of squares. For one of the square sums
put \(m=\lambda r,\ 0<|r|<2U,\ W=4PJU\). Then
\(d=-Gm\bmod F,\ |d|<2^{20}F,\ |m|<W\).
There are at most \(2^{21}\) possible signed \(d\)
per \(m\) and \(3W/F\) possible \(m\) per \(d\).
Each \(m\) comes from at most \(\tau(|m|)\)
decompositions. Cauchy–Schwarz gives
\[
 \sum_{b,d}\tau(|d|)^2
 \le \sqrt{(2^{22}W2^{84})(2^{23}W2^{420})}
 <2^{275} W .
\]
The first factor uses \(\tau^2\le d_4\) and the second
\(\tau^4\le d_{16}\), by the
[divisor moment argument](prime_norm_half_lottery_hasse.md).
Here \(1+\log W<2^{28}\).
Each pair fixes at most one \(a\). Accounting for
both shared-key possibilities and fewer than \(2^{160030}\)
ordered label choices, the expected repeated count
is below \(2^{-754757}\).

If one difference is zero, the other equals a fixed
nonzero integer at each slope. The
[divisor ceiling](prime_norm_half_lottery_period.md)
bounds its realizations by \(2^{17200003}\).
The first equation fixes the remaining unary modulo
\(B\), leaving at most \(U/B\) terms. Even before
using the stronger modulus from a fixed prefix this
costs at most \(2^{-94286060}\) per side. Two zero
differences would mean the identical witness.
These estimates hold simultaneously for arbitrary
opposite translations of the input tapes, since the
modular difference bounds are translation invariant.

In particular the expected shortfall of nonzero raw
block answers relative to the number of representations
is below \(2^{-754000}\). Indeed a block pair with
\(h\ge2\) matches loses at most \(h\le h(h-1)\) entries,
while one match contributes a nonzero weight. The same
expectation controls the probability of any repeated
key by Markov. Thus even the binary parity component
almost always locates one nonzero block answer per
representation **if** the productive blocks can be
found. This does not recover a missing weight from
an unknown block.

### Concentration on prescribed virtual rows

Take any fixed set of \(j\) bit positions in
\([10,80000)\). Use the \(T=2^j-1\) nonzero row
numbers supported on that set. They are all outside
the actual packet. Write \(L\) for the part of
\(P|t-t'|\) coprime to \(M\), including powers.
It has fewer than \(2^{80025}\) possible residue
classes. At most 3,201 prime factors exceed \(2^{25}\).
Using the [prime product bound](quadratic_line_radius_strip_dense.md)
through \(2^{25}\) and \(e^x\le1/(1-x)\) gives
\[
 L/\varphi(L)\le(31/3)/(1-3201/(2^{25}-1))<10.34 .
\]

For distinct rows freeze \(z=a+\lambda t\) as in
the [packet pair estimate](prime_norm_half_lottery_euler.md).
The enlarged range has length less than \(2^{80001}K\).
The fixed anchor prefix adds one linear congruence on
\(b\) modulo \(2^p\), yielding an interval in a progression
of power-of-two step or no terms. Consequently the second
label's step has exactly the prime support of \(ML\).
At each prime of \(L\) the exponent is precisely its
exponent in \(L\). For the main term return to fixed
slope and sum the first label by residue modulo \(L\).
The first step in \(a\) was \(2^p\), a unit there.
The label difference at this slope is
\(\Delta=M\lambda(t'-t)+96F(i'-i)\).
As the columns \(i,i'\) vary, the column step is
invertible at \(L\).

**Prime flags.** Assume Dirichlet GRH. Given that the
first label is prime, only its unit residues occur.
Counting the unit classes allowed for the second as well
multiplies the product of the marginal main upper bounds
by
\[
 \prod_{\ell\mid L,\ \ell\ {\rm prime}}
       \left(1+\frac{c_\ell(\Delta)}{(\ell-1)^2}\right)
     = \sum_{d\mid\operatorname{rad}(L)}
                          \frac{c_d(\Delta)}{\varphi(d)^2}.
\]
Here \(c_d\) is the Ramanujan sum over primitive
frequencies modulo \(d\), with \(c_\ell=\ell-1\)
on equal residues and \(-1\) otherwise. The product
follows by counting respectively \(\ell-1\) or
\(\ell-2\) allowed residues, relative to two unit
fractions. Prime factors already in \(M\) give no
additional penalty. The two endpoint errors after
normalization are at most \(2^{k+30+80002+p}/J\)
and \(2^{k+30+80025+p}/K\) before harmless density
factors. Both are below \(2^{-835000}\). This uses
the [finite GRH count](quadratic_line_radius_strip_grh.md)
on each nonempty interval and bounds the second
main density by less than one in the first error.

For \(d>1\), average over both columns. With
\(r=n\bmod d\), the absolute average of \(c_d(\Delta)\)
is at most \(r(d-r)/n^2\le d/n\) in the sense of the
absolute value **after** averaging. Indeed, on each
frequency the two column sums give a squared modulus
times a phase. Bound by every nonzero frequency and
use Parseval on the two balanced counts. Hence the
average multiplier is at most
\[
 1+\frac{\prod_{\ell\mid L}(1+\ell/(\ell-1)^2)-1}{n}
 <1+11/n ,
\]
where products indexed by \(\ell\) are over primes.
Use \(1+\ell/(\ell-1)^2=(1-1/\ell)^{-1}
(1+1/(\ell(\ell-1)))\) and the earlier 1.12 bound.
Keep the same actual guard product in the single lower
and upper estimates. Their ratio is at most \(H/(H-34)\)
up to negligible endpoint errors. A row count bounded
by \(n\) has second moment at most \(n\) times its
mean. At \(j\ge96\) the relative within-row contribution
is below \(2^{27}/T<2^{-68}\). The total relative variance
is below
\[
 (H/(H-34))^2(1+11/n)-1+2^{-67}<.00036 .
\]

**Representation counts.** Conditional on the specified
guards the following uses only elementary counts. The
[signed divisor formula](prime_norm_budget.md) gives
a single-label mean
\(\mu=\pi\prod_{p_j}(1+1/p_j)/(2\sqrt3)\) up to
\(2^{-900000}\). For a step having the additional
coprime part \(L\) and label \(x\bmod L\), multiply
the main term by
\[
        W_L(x)=\sum_{d\mid L}\chi_{-3}(d)c_d(x)/d .
\]
To see this, a short divisor \(v\) has main frequency
\(\gcd(v,L)/v\) if the gcd divides \(x\) and \(v\)
is prime to \(M\), zero otherwise. Group by
\(s=\gcd(v,L)\) and sum over \(v/s\) coprime to
\(ML/s\). Relative to the original mean this gives
\(\sum_{s\mid(x,L)}\chi_{-3}(s)
 \prod_{\ell\mid L/s}(1-\chi_{-3}(\ell)/\ell)\).
Expanding recovers the displayed Ramanujan sum.
Each local weight is nonnegative and its average
over residues is one.

For an interval of length \(m\), divisor rounding costs
at most \(2^k\) counts. The normalized tail is below
\(2^{-165000000}\) by inclusion-exclusion on the
remaining unit conditions, bounding the sum of the
\(s\)-weighted errors by \(2^{\omega(M)+1}L^2\)
times a constant divided by the minimum square root
above \(2^{k-17}\). In the frozen step the first
representation count multiplies the second rounding
error. Its sum over the entire containing interval
of \(z\)'s is below \(2^{80002}K\) by the same
estimate at \(L=1\). In the regrouping step the
second weights sum to \(L\). Both errors are again
below \(2^{-834000}\) after normalization.

By orthogonality the correlation of the two weights
at shift \(\Delta\) is
\(\sum_{d\mid L}c_d(\Delta)/d^2\).
Apply the same column bound, now over **all** divisors.
The excess is at most
\((\sum_{d\mid L}1/d-1)/n\le(10.34-1)/n\).
The fourth-power control for a single label uses
\(r(N)\le\tau(N)/2\). There is some \(v\mid N\),
\(v\le\sqrt N\), with \(\tau(N)\le2\tau(v)^2\).
Take half the exponent rounded down at each prime
of exponent at least two, and the smallest half
rounded down of the single primes. Thus
\(r(N)^2\le d_{16}(v)\). Sum over \(v\le 2^k\)
with frequency at most \(1/v+2^p/K\). This bounds
the second moment by
\[
       (1+2^{k+p}/K)(1+k\log2)^{16}<2^{433}.
\]
Cauchy–Schwarz covers a pair of columns on the same
row. At \(j\ge512\), since \(\mu>.9\), the relative
variance including all errors is below
\((10.34-1)/n+2^{-76}<.00030\).

### Consequence for partial low matching

With probability above .9985 in the prime calculation
there are more than \(2^{j-13}\) virtual prime witnesses.
With probability above .9987 in the representation
calculation there are more than \(2^{j+13}\) virtual
representations. These follow by Chebyshev at half
the mean and include the repeated-key and carry losses.
The count can be forced separately for **any fixed**
choice of the retained prefix and of the omitted bit
set. The statement does not optimize omitted positions
after observing a draw.

All such witnesses have \(j_{\rm left}+j_{\rm right}=H_0-1\)
and \(x+y=U-1-Bt\) on the good event. The latter differs
from all ones only on the omitted bit set translated by
\(\log_2 B\). Even the stricter filter asking for the
observed bits of **row zero** accepts them. No physical
match shares either high key with one of these witnesses.
Thus its block pair has zero exact answer after the low
contraction. Even if every partially agreeing entry in
each block pair is first added in the binary or field
coordinate, it cannot cancel this witness. Such entries
are themselves virtual or physical matches in the
extended panel and their high keys are distinct.

For 40,000 omitted bits this gives more than
\(2^{40013}\) such pairs from representations alone,
and for 512 more than \(2^{525}\). Even \(2^{83}\)
one-bit visits at 320 decimal GB/s would take over
\(2^{16}\) years. The bound concerns enumerating
partial matches. It leaves full tests of the low sum
before emission and implicit summation open.

### Arithmetic checks and status

Run [the replay](prime_norm_half_lottery_blocks.py)
in the same [offline setup](prime_norm_half_mix.md).
Two independent prime-researchers proposed and
audited the high summation, virtual rows, character
averaging and repeated-key counts.

* All 1,036,288 monomial tests passed. Omitting
  cancellation, the adjacent carry or the corner changed
  3,600, 2,968 or 632 answers. The 344 weighted tests
  covered 3,428 block pairs with 5,312 matches and
  1,877 nonzero answers. Repeated hits canceled to zero
  in 102 nonempty block pairs.
* All 1,960 column averages, 42 prime-power tests, 301
  correlation shifts and 16 shared-step cases passed.
  Replacing the second modulus by its radical changed
  37 weighted correlations. The divisor witness passed
  on every integer through 4,096. Two low-priority M4
  runs used 3.24 CPU seconds, 3.45 summed wall and
  57,851,904 bytes peak RSS. No accelerator, cloud,
  new target labels or fitted rates.
* The two-part rule is exact on the original packet.
  Keep its candidate supply, guards, annual prices,
  uncertainty and .50888450 conditional floor using
  four 26-bit coefficients. The eight-packet reporting
  option still requires every raw hit, or certification
  of overflow, within its 11,106,690–13,100,394 remaining
  seconds. There is no demonstrated affordable procedure.
  The [direct projection](prime_near_precision.md)
  remains 139,017–159,354 years at 50%.
