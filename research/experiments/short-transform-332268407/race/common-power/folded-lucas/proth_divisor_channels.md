# Searching the survivor list with 23 divisibility decisions

A decision on a group of labels asks whether a specified **125-bit
prime divides the number of units** modulo the group's product.
At most 23 such decisions can locate a prime or report no hits in
5,900,000 selected survivors. The total number of labels across all
queried groups is at most 5,900,000. Under the two assumptions below
the lower bound on the probability of finding a prime with these
answers is **50.13876%**. This covers any number of hits.

The decisions are still expensive. The first product alone takes over
122 decimal TB in dense binary form. A practical evaluator would have
to work with the input description or smaller batches. The
[power-map experiment](proth_divisor_permutation.md) rules out two
specific ways of estimating the answers from short calculations.
[Replay](proth_divisor_channels.py) · [Native residue checks](proth_divisor_channels.cpp)

## One bit per decision

Use the [26 multiplier primes](proth_divisor_order.md) \(p_i\),
\(w=\prod p_i\), \(B=2^m\), \(m=332192816\), and \(n_j=1+B h_j\)
where \(h_j\) is the product selected by the bits of \(j\).
Let \(P\) be the product of any selected labels from the
[verified survivor bitmap](proth_divisor_band.md). Define
\[
 U(P)=\#\{0\le x<P:\gcd(x,P)=1\}
     =\varphi(P)=\prod_{r^a\parallel P}r^{a-1}(r-1)
\]
with prime \(r\). Pick a bit \(i\) that is set in every selected
label. Then \(n_j\equiv1\bmod p_i\), so \(p_i\nmid P\).
Thus \(p_i\mid U(P)\) exactly when **some prime factor**
\(r\mid P\) is 1 modulo \(p_i\). A prime candidate always gives a
positive answer. A composite could give a positive answer if a
proper prime factor meets the same condition.

Take two disjoint blocks of 2,950,000 survivors each in increasing
label order.

| Block | Allowed label residues mod 8 | Required bit | Last label |
|---|---|---:|---:|
| First | 1, 3, 5 | 0 | 45,537,993 |
| Second | 2, 6, 7 | 1 | 45,555,575 |

Append a final empty position to the second block. Ask about the
first block. If positive, retain the first block. Otherwise retain
the second, including the empty position. At each further step ask
about the first \(\lfloor L/2\rfloor\) positions of the retained
length \(L\), using its block's required bit. A positive answer
retains that half and a negative answer retains the rest.
The empty position can only be in the unqueried half. With correct
answers the final position is a prime label if any exists, otherwise
the empty position.

Each question visits at most as many labels as it removes from
consideration. Starting at 5,900,001 positions and ending at one
therefore costs at most 5,900,000 visits. The question count is
\(\lceil\log_2(5900001)\rceil=23\), the information minimum to
distinguish no hits and every possible singleton by yes/no answers.
For a proposed label require the base-three Proth proof and
independent verification. The [previous allowance](shift_budget.md)
reserves 27,022,998 seconds for selection, about **4.58 seconds
per visit** including the cost of evaluating the decisions.

## Probability assumptions and explicit error bounds

Use the marginal rate and shared-residue bounds of the
[band calculation](proth_divisor_band.md) on these two blocks.
In addition, for each surviving label assume an upper probability
of \(1/\varphi(d)\) that any specified unsieved integer
\(1<d\le\sqrt{n_j}\) divides it, for the progressions below.
This models unknown divisors using the already computed residues
modulo the multiplier primes. It is unproved for the fixed candidates.
The two assumptions must apply together. The bounds use no
independence between these events or between different labels.

Put \(Z=2^{22}\), \(X=2^{166098021}>\sqrt{n_j}\).
For any possible divisor under consideration, its distinct prime
factors in increasing order satisfy \(r_k\ge Z+k\) by the sieve.
There are at most \(\lfloor166098021/22\rfloor\) of them. Hence
\[
 \frac d{\varphi(d)}\le\prod_{k=1}^{\omega(d)}
       \frac{Z+k}{Z+k-1}\le 1+\frac{\lfloor166098021/22\rfloor}Z
       < 2.801 .
\]
If a proper \(r\equiv1\bmod p_i\) divides a label with bit \(i\)
set, its cofactor is also 1 modulo \(p_i\). The smaller of the
two is \(1+2p_i t\) with \(1\le t<X/(2p_i)\). The extra signal
risk per label is at most
\[
  2.801 H,\qquad H=(1+166098021\cdot0.694)/2^{125},
\]
by the harmonic sum, \(p_i>2^{124}\) and \(\log 2<0.694\).
The union bound over both blocks is **below \(4.478\cdot10^{-23}\)**.
It covers every adaptive query at once. Subtracting it from the
lower probability of any hit gives \(0.5013876393\) rounded down.
The calculation describes selection conditional on obtaining the
unit-count answers. It supplies no discovery time or prize odds.

## Reading the whole sum from bounded precision

The same primes also remove a precision problem in the
[additive selector](proth_divisor_derivative.md). Here allow any
subset of the 11,592,535 survivors. Assume that no proper prime
factor of any included candidate is 1 modulo **any** \(p_i\).
The computation below verifies \(\gcd(P,w)=1\) and bounds the
additional risk for bits that are absent.

For \(F(z)=\prod_{r^a\parallel P}r^{a-1}(r-1+z)\), write
\(U=F(0)\) and \(V=F'(0)\). In terms of gcds, \(V\) counts residues
whose gcd with \(P\) is a positive power of just one prime. If
\(e_i\) prime labels have bit \(i\) set, then
\[
 v_{p_i}(U)=e_i,\qquad
 Bw\,\frac VU=Bw\sum_{r\mid P,\ r\ {\rm prime}}\frac1{r-1}
   \equiv S=\sum_{j:\ n_j\ {\rm prime}}\frac w{h_j}\pmod w .
\]
Every prime label occurs just once in \(P\) since it exceeds each
nonzero difference of multipliers. Its denominator is \(Bh_j\);
all other denominators are units modulo \(w\). The terms are
interpreted after cancellation. The zero label is already composite.
Thus the largest possible \(S\) is at most \(\prod_i(1+p_i)-w\),
a 3,105-bit integer strictly below \(w\). This one residue determines
the ordinary integer for any number of hits. Also \(\gcd(U,w)\)
alone encodes the bitwise OR of all hit labels.

For a cap \(c\) on the largest \(e_i\), take \(u=U\bmod w^{c+1}\)
and \(v=V\bmod w^{c+1}\). Compute \(d=\gcd(u,w^{c+1})\).
If \(d\nmid w^c\), at least one channel needs more digits.
Otherwise \(d\mid wv\) and \(u/d\) is invertible modulo \(w\).
Return
\[
                   B(wv/d)(u/d)^{-1}\bmod w .
\]
Division leaves precision at least \(w\) since \(d\mid w^c\).
For up to two hits this needs at most **9,673 bits per count**.
On the same full survivor list the binary method loses at least
6,626,467 bits from its denominator alone by the
[lcm bound](proth_divisor_eliminate.md),
\(\omega(P)>(m\cdot11592535-649\cdot3^{26})/(m+3225)\).
The odd-prime calculation exchanges the binary method's unconditional
identity for a modeled exclusion of interfering factors.

## Checking every missing bit on the actual list

For \(i\) absent from \(j\), a proper prime factor \(r\equiv1\bmod p_i\)
has cofactor \(n_j/r\equiv n_j\bmod p_i\). I checked all
**150,701,533** such pairs. The least residue of \(n_j\) was
**389411854920518221826009141675**, at bit 22 and label 33,845,561.
Every residue exceeds \(2^{98}\). This also proves \(p_i\nmid P\)
even on groups with mixed bits.

For \(r\le X\) the first progression still costs \(2.801H\).
For \(r>X\), the smaller cofactor is in one odd class modulo \(2p_i\).
The first possible positive term exceeds \(2^{98}\); all later terms
cost at most the same harmonic bound. Even charging both progressions
to every pair, the full risk is at most
\[
  26\cdot11592535\cdot2.801(2H+2^{-98})<7.24\cdot10^{-21}.
\]

The native check splits the label into two 13-bit parts and computes
\(a,b<p_i\) with \(ab\equiv Bh_j\bmod p_i\). The first path uses
two 64-bit Montgomery steps and saves the minimum in every channel.
Python verifies the winning label of each channel directly.

The second path estimates \(R\{ab/p_i\}\) for \(R=2^{64}\) with
braces denoting fractional part. Write
\(\lfloor R^3a/p_i\rfloor=c_0+c_1R+c_2R^2\) and \(b=b_0+b_1R\).
The low word of
\[
 c_2b_0+c_1b_1+\lfloor c_1b_0/R\rfloor+\lfloor c_0b_1/R\rfloor
\]
underestimates the target by less than four provided it cannot wrap.
The two fractional parts, \(c_0b_0/R^2\) and the initial truncation
\( <b/R^2<1/8\) give this bound. The program rejects the top four
word values and encountered none. Its minimum bucket 337760941704
proves a lower bound of 389411853106801208899984687104 by using
\(p_i/R>2^{60}\). Both arithmetic paths use the same input tables.

## Controls and cost

The replay verified 48 small groups meeting the assumptions and
encountered 66 groups with interfering factors at small parameters.
It directly counted gcd classes on 34 products. A separate calculation
checked 928,027 residues across 63 small products. For example
\(B=4\), \(p_i=3,5,7\) and labels 1, 3, 4 give \(P=22997\),
\(U=20160\), \(V=2736\), \(S=57\).

Four small searches used directly enumerated unit counts. They found
113 in either block, identified an empty search and returned the
deliberate false signal \(481=13\cdot37\) with anchor 3. Both factors
are 1 modulo 3. The base-three check rejected 481.

At full multiplier width, 288 supplied hit sets tested the projection
and 517 tested navigation through the actual mask. A replay including
the four searches took 8.72 seconds including compilation on one
low-priority Mac core, 3.59 seconds through the residue checks.
The actual unit counts and prime positions remain unknown.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_divisor_channels.py
