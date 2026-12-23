# Exact first nonzero binomial moment on a power-of-two center

## Protocol · 2026-12-19

For \(n=2k+1,\ A=2^{n+2}\), odd \(w>0\) coprime
to three, \(w^2<A\), write \(T=(w^2-1)/8\).
Predict that the first odd XOR of
\(f(A-w^2)\binom{T}{j}\) occurs exactly at \(j=k\).
This would locate the last nonzero full residue
table and evaluate **every** entry there.

* Generate every unordered triple by a two-branch
  descent on \(a^2+b^2+3c^2=4^{k+1}\). Compare
  actual signed pairs with the direct positive
  ternary representations for \(1\le k\le8\)
  and fresh \(9,10\). Compare the entire Boolean
  coefficient arrays of the final signed \(w\)
  and \(T\) with the claimed 2-adic valuations.
  Require each singleton in \(T\) to be odd.
  Include a control without the terminal bit.
* Compare the whole series through degree \(k\)
  on all branch words through \(k=14\), and the
  dyadic class boundary at depths four through
  six. Ask an independent researcher to check
  the prediction from the divisor labels. Reprice
  the paired orders at the improved depths, check
  the next obstruction and a prime critical height.
  Reject on any mismatch. Use small low-priority
  local checks and symbolic bounds only.

Before the first run include the prediction
\([z^{k+1}]F_k=k\bmod2\) from a second researcher,
where \(F_k=\bigoplus_w f(A-w^2)(1+z)^T\).
Test the case one step before the critical table.
Also measure how often an individual terminal
path has an unmarked label or a marked composite.
Check both targets at one additional bit with
the actual expanded trace polynomial, including
the carry from the 29-seed. Test the companion
at \(2^{30}-3\) and \(2^{30}-1\) analytically.

The first extra-bit attempt moved the 29-seed
off minus one. An exploratory scan at 31 bits
covered prime seed heights 31 through 67,
excluding primes below 31. It found an odd count
at 59 and an even count at 61. Before the paired
test require the first three eligible primes above
\((2L+4096)/59\), an exact odd minus-one answer
after removing both lifts, and the size-gap
inequality for each seed height. Verify the five
small labels using explicit primality or
odd-valuation certificates. Price the largest
proof and the remaining margin.

## The exact cutoff

For \(k\ge1\) put \(n=2k+1,\ A=2^{n+2}=8\cdot4^k\).
In \(\mathbb F_2[z]\) define
\[
 F_k(z)=\sum_{\substack{0<w<\sqrt A\\(w,6)=1}}
           f(A-w^2)(1+z)^{(w^2-1)/8}.
\]
Then
\[
               \boxed{\operatorname{ord}_z F_k=k.}
\]
For \(s\ge4,\ R=2^{s-3}\), the table of XORs
of \(f(A-w^2)\) by \(w^2\bmod2^s\) vanishes
**if and only if** \(k\ge R\). At \(k=R-1\)
every one of the \(R\) compatible classes is
odd. At \(k=R-2\ge1\) exactly the classes
\(w^2=1\bmod16\) are odd. These are exact full
rows. To obtain the corresponding label residue
subtract the square from \(A\).

### A path for each representation

Use the [Euler marker](quadratic_line_radius_strip_singular_grid_telescope.md)
on the class seven modulo 24. Its value counts
positive odd \(x,y\) with \(x^2+6y^2=A-w^2\)
modulo two. On the resulting ternary equation
the two unit squares sum to two modulo three,
so both \(w,x\) are prime to three. Replace the
unordered positive pair by its half-sum and
absolute half-difference, calling the even one
\(a\), the odd one \(b\). Write \(c=y\). Then
\[
                 a^2+b^2+3c^2=4^{k+1}.
\]
Reduction modulo eight gives \(a=2\bmod4\).
The pair is recovered as \(\{|b+a|,|b-a|\}\).
At \(k=1\) the sole positive triple is \((2,3,1)\).

Each further level has two children, modulo
independent signs, given by
\[
             (a',b',c')=(2b,3c+\delta a,c-\delta a),
                         \qquad\delta=\pm1 .
\]
The norm quadruples. To invert, sign \(b',c'\)
so \(b'+c'\) is divisible by four. Since both
are odd this fixes the signs up to simultaneous
negation. The inverse
\[
      b=a'/2,\qquad c=(b'+c')/4,\qquad
                    \delta a=(b'-3c')/4
\]
first works with either simultaneous sign. Its
norm is the parent norm. Since \(b\) is odd,
reduction modulo four forces \(c\) odd and
\(a\) even. Modulo eight then forces
\(a=2\bmod4\). Thus neither is zero. Choose
the simultaneous sign giving \(c>0\), then
take \(a>0\) and read off \(\delta\). Every parent
has exactly two distinct children. Changing
the signs on a parent permutes those branches.

After \(k-1\) internal signs use one terminal
sign for \(w=b+\delta a\) and \(x=b-\delta a\).
Take absolute values at the end. This counts
every ordered representation exactly once.
It does not count the labels once each. Two
different representations of one label cancel
in its parity.

### The valuation on the sign bits

Keep the signed triples. In coordinates
\((B,b,c)=(a/2,b,c)\) the internal update for
\(\delta=1-2u\), \(u\in\{0,1\}\), becomes
\[
      (b,\ 3c+2B-4uB,\ c-2B+4uB).
\]
The terminal formula is \(w=b+2B-4uB\).
Each bit is used once. Thus the coefficient
of a nonempty set \(S\) in the multilinear
integer polynomial for \(w\) is divisible by
\(4^{|S|}\). For a singleton the valuation is
exactly two. After division by four an internal
flip enters as \((0,1,1)\bmod2\), since \(B\)
is odd. Every following constant matrix keeps
the last two components odd, and the terminal
projection reads the middle one modulo two.
A terminal flip itself contributes \(-4B\).
This works on every subcube with other signs
fixed, with the number of free bits denoted \(r\).

For \(T=(w^2-1)/8\), reduce \(u^2=u\) when
multiplying the polynomials. The coefficient
\(t_S\) of any nonempty monomial satisfies
\[
               v_2(t_S)\ge2|S|-2.
\]
Distinct monomials in the square have the extra
factor two, and identical ones have twice their
original valuation. Every singleton coefficient
is odd by the preceding exact bound and oddness
of the constant value of \(w\).

Write \(u_S=\prod_{i\in S}u_i\). On the Boolean
cube we have the formal power series identity
\[
 (1+z)^T=(1+z)^{t_\varnothing}
       \prod_{S\ne\varnothing}
       (1+u_S((1+z)^{t_S}-1)).
\]
Negative exponents use formal inverses. A nonzero
integer \(t\) gives order \(2^{v_2(t)}\) in
\((1+z)^t-1\) by Frobenius, including negative
\(t\). An occupied factor therefore costs at least
\(4^{|S|-1}\) degrees. This is strictly greater
than \(|S|\) for every nonsingleton. Summing over
the cube kills every monomial missing a variable.
The unique way to cover all \(r\) variables at
degree \(r\) is to choose every singleton, each
with leading coefficient one. This proves the
claimed order, also on any sign subcube with
\(r\) in place of \(k\) for the **representation**
sum. On the full cube it proves the label result.

Now work modulo \(z^R\). With \(Y=1+z\), this
is \(Y^R=1\). The coefficient of \(Y^j\) is
the parity for \(T=j\bmod R\). Thus vanishing
is equivalent to \(k\ge R\), and at the last
nonzero height \(z^{R-1}=(1+Y)^{R-1}\) has all
\(R\) coefficients one.

## Two more coefficients

Two prime-researchers checked the descent and
independently extended the leading coefficient.
On any sign subcube let \(g_0,g_1\) be \(T\) at
the all-zero and all-one free-bit endpoints,
\(\lambda_i=T(e_i)-g_0\), \(h=(g_0+g_1-r)/2\).
The coefficients at \(r+1,r+2\) are, modulo two,
\[
              h,\qquad \binom h2+\sum_i(\lambda_i^2-1)/8.
\]
Indeed let \(m\) count the \(\lambda_i=3\bmod4\).
A singleton factor after removing its leading
power contributes \(1+b_i z+b_i z^2\bmod z^3\),
where \(b_i=[\lambda_i=3\bmod4]\).
At relative degree two the only additional
possibility is a pair replacing two singletons,
giving \(\sum_{i<j}t_{ij}/4\bmod2\). The second
coefficient is therefore
\(\binom{g_0+m}2+m+\sum_{i<j}t_{ij}/4\).
Expanding \(h\) modulo four gives
\(g_0+m+2\sum_i\lfloor\lambda_i/4\rfloor+
2\sum_{i<j}t_{ij}/4\). This yields both formulas.

For the full cube the [independent finite
calculation](quadratic_line_radius_strip_singular_grid_tree_check.py)
tracks the two endpoint triples modulo 32, the
set of one-flip triples with odd multiplicity,
and \(k\bmod8\). Each step advances old flips
by the positive branch and toggles the negative
branch of the positive endpoint. Add the terminal
flip separately when reading out. These residues
fix \(T\bmod8\) and the two displayed bits.
The complete state repeats after a prefix of
three and period eight. The two-bit outputs,
first coefficient in the low bit, are
\(3,0,3\mid2,1,0,3,2,1,0,3\). Thus
\[
 [z^{k+1}]F_k=k\bmod2,\qquad
 [z^{k+2}]F_k=\binom{k-1}{2}\bmod2\quad(k>1)
\]
with the second bit one at \(k=1\).
At \(k=R-2\) only \(z^{R-2}\) remains modulo
\(z^R\), giving the even \(T\) classes. At
\(k=R-3,\ R\ge8\) the sum \(z^{R-3}+z^{R-2}\)
gives \(T=1,2\bmod4\).

## Target consequences and costs

The [trace deletion](quadratic_line_radius_strip_singular_grid_order.md)
paired \(29q,31q\). For the three smaller \(q\)
the new cutoff gives raw zeros through 30 bits,
forcing 8,538 normalized pairs at that depth
including minus one. The three larger \(q\) give
raw zeros through 31 bits. The 29-seed then
shifts by \(2^{30}\) upon squaring its lift.
Again 8,538 pairs are forced at each \(q\).
The minus-one pair is **even**, and its sibling
at \(w^2=1+2^{30}\bmod2^{31}\) is odd.

### Restoring minus one at depth 31

Take \(q=11260861,11260877,11260889\) and instead
pair \(n=59q,61q\). These five prime factors
all avoid seven modulo 24. Both raw rows vanish
through 31 bits, and both lifts from the shared
\(q\)-row act by odd powers on the square residues.
At \(w^2=1\bmod2^{31}\) the contributing small
seeds at the two heights are as follows.

| Height | \(W\) | Evidence on \(2^{d+2}-W^2\) |
| ---: | ---: | --- |
| 59 | 1 | Prime \(2^{61}-1\) |
| 59 | \(2^{30}+1\) | Simple divisor 535103, equal to 23 modulo 24 |
| 61 | 1 | Simple divisor 73 |
| 61 | \(2^{30}+1\) | Simple divisor 17 |
| 61 | \(2^{31}-1\) | Simple divisors 7 and 36583 |

A lone simple divisor outside seven modulo 24
rules out the mark, since the remaining factor
cannot be a square. The [separate check](quadratic_line_radius_strip_singular_grid_order_check.py)
uses Lucas–Lehmer and verifies the simple
valuations by trial arithmetic. Thus exactly one
of the two exact-order minus-one classes is odd
at each \(q\). The [size argument](quadratic_line_radius_strip_singular_grid_order.md)
uses \(2n_{\min}-n_{\max}+2>2L\) for each base
and \(L=332192807\). At most two of the three
pairs can contain even one off-size position.
At least one intact pair has an odd answer with
**every** label above \(2^L\), and every marked
core exceeds \(2^{54}\) by the same reduced-form
count. The location of a mark within it is unknown.

| Base | Minimum \(n\) | Maximum \(n+2\) | Proof exponent \(a\) | Proof positions exceed | Projected proof and replay, T4-days |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 59 | 664,390,799 | 664,392,453 | 221,464,153 | \(2^{110731245}\) | 171.47–220.19 |
| 61 | 686,912,521 | 686,914,231 | 228,971,412 | \(2^{114484847}\) | 177.29–227.65 |

The same upper-height pricing leaves 62.35–112.71
days on the larger row with 75 reserve days.
The 31-bit cells each contain more than
\(2^{332195367}\) above-threshold positions
even after deleting all proper lifts, by the
progression count in the trace note. Only a
fraction below \(2^{33-a}\) meets the proof
residue, by comparing the two roots modulo
\(2^{a-1}\) with the complete coarse progression
count. The prime supply, sieve, localization,
retries and full implementation costs are open.

### Direct critical tables

At \(s=32\) use the two neighboring heights
\(n=1073741821,1073741823\), i.e. \(k=R-2,R-1\).
Each raw minus-one cell is odd. The size inequality
holds across the two heights with 409,356,207
bits to spare, hence one entire minus-one cell
is above \(2^L\). Each full cell has more than
\(2^{536870876}\) positions by the progression
count. Here no proper lifts were removed.
The proof modulus uses \(a=357913943\). Holding
the same throughput fixed gives 277.13–355.84
T4-days for proof and replay alone.

At \(s=33,\ n=2^{31}-1\), primality of this
height leaves just the core-seven lift from
height one. The critical table has \(2^{30}\)
odd square classes. At most one class contains
a position at or below \(2^L\), and only one
can contain the proper lift. Thus at least
\(2^{30}-2\) distinct in-band classes have
marks of exact order \(2^{31}-1\), each with a
different prime core. Proof and replay at the
upper size project to 554.26–711.68 T4-days,
already beyond the single-device year.

### Verification and limitations

The [signed replay](quadratic_line_radius_strip_singular_grid_tree.py)
checked 32,766 paths, 2,046 direct triples,
4,072 Boolean coefficients including 110
singletons, and 42 complete class tables.
Removing the terminal sign drops the first
nonzero degree by one. At \(k=14\), the 16,384
paths reach 7,569 different labels. Only 2,713
paths lead to primes, 689 lead to marked
composites and 12,982 to unmarked labels.
Holding some signs fixed changes multiplicities.
An odd subcube on a small list of paths cannot
by itself certify a label mark.

The independent replay used a root sieve on
123,574 labels, finding 20,773 primes and 1,923
extra marks. It matched 131,070 representations,
65,534 inverse edges, 216 boundary checks and
29,523 subcubes including both tails.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_tree.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_tree_check.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_order_check.py
~~~

The first tree run used .56 M4 CPU and .58 wall
seconds. The independent check took .24 CPU and
.25 wall seconds. The exploratory seed scan,
paired test and independent extra certificate
took .07, .08 and .03 CPU seconds and .09, .10
and .04 wall seconds. The order replay before
the extra certificate is charged in its own
note. Total here .98 CPU, 1.06 summed wall
seconds, peak 39,387,136 bytes. No target
powers, training, GPU or cloud. The [direct
comparison](quadratic_line_deep.md) remains
252,934–253,125 T4-years at half odds.

The next test is to retain the parity of **all**
representations of each selected \(w\) while
shrinking a sign cube. A union of complete
fibers would suffice. Compare the cost of
identifying these fibers with the cost of
evaluating the original labels.
