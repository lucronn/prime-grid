# An identity minor after the primitive and trial-factor tests

## Protocol · 2026-12-19

At one prescribed low signed logarithm, split the free signs into
two consecutive halves. Predict an identity minor in the actual
indicator of primitive content and survival of the trial sieve.
Its off-diagonal zeros should be forced by common divisors **above**
the trial limit. Require the minor to persist for arbitrary unit
weights on the surviving words, including the monomials recording
all remaining high address digits. Check whether summing over two
internal signs, before forming the matrix, preserves a minor even
when these signs lie on opposite sides. Distinguish this from
extracting one prescribed coefficient of the resulting polynomial.

Use a single common sign stream on a product of antipodal shells.
Certify 512 distinct suitable primes between \(2^{45}\) and \(2^{46}\)
by their Proth witnesses and check the production exponents with
integer arithmetic. For small words compare inverse axis states to
direct integral gcds at seven and 17. Use free lengths 8, 10, then
12 and 14 with a single fixed final sign. For each placement type
of two deleted signs, look for all reversed endpoint pairs in
the same frozen class at seven. Check the actual four-term sums
and the surviving high monomials by direct enumeration. Include
controls omitting the common-divisor test and the response test.
Reject a claimed minor on one wrong entry. Use no large powers,
candidate search or accelerator.

### Extension before the two-copy checks

For any balanced partition of the free signs, freeze the wrong-color
signs in each chronological half. Predict that random frozen values
give a small average collision excess for the two remaining walks.
Use a pair of copies sharing the frozen randomness. Test the shared
and independent transitions on the seven-shell for every pattern
through length seven against direct conditional collisions. Include
an all-independent control and check the production constants for
the resulting arbitrary-order minor.

## Fixed low digits with arbitrary high weights

Take \(K=166490646\), fix \(1\le s\le128\) final signs, and split
the \(r=K-s\) free signs into consecutive halves \(P,S\), differing
in length by at most one. At a fixed \(y\bmod2^m\) retain the words
with [signed logarithm](quadratic_line_radius_strip_singular_grid_cmspinprefix.md)
\(Y=y\bmod2^m\), primitive content and no prime of \(N\) through
\(Z\), for any \(2\le Z\le2^{45}\). Give every retained word any
unit weight in a nonzero commutative ring and every other word zero.
The matrix indexed by the **actual signs** \(P,S\) contains a
diagonal submatrix with unit diagonal of size greater than
\[
 \begin{array}{c|r|r}
    \text{depth}&\text{original}&
       \text{after summing any two free signs}\\ \hline
    m\le K/3-5000 & 2^{35}&2^{24}\\
    m\le K/3-70000&2^{507}&2^{496}
 \end{array}                                                        \tag{1}
\]
Require \(m\ge2\) in the original column and \(m\ge3\) in the
last. Without a specified suffix one can fix the last sign and
take the resulting submatrix.

For example, at full address depth \(m_*>m\) use the monomial
\(X^{(Y-y)/2^m}\) with \(X^{2^{m_*-m}}=1\), or with that power
equal to minus one for a signed fold. These are units over
\(\mathbb Z/2^j\) for every \(j\ge1\). Further reducing at
\(X=1\) over \(\mathbb F_2\) gives the ordinary parity entries
after all high digits are summed. The same bound applies to any
separable sum \(\sum_i a_i(P)b_i(S)\) giving the matrix, by
reducing the unit minor modulo a maximal ideal. The output address
is fixed at the stated low depth, with no address index among the
columns. Extracting a **single** high coefficient can discard every
unit in the minor. This is a limit on such separable intermediate
tables, with no general scalar parity lower bound.

## Forcing the zeros

Use \(h=40\) or 512 distinct primes \(2^{45}<p<2^{46}\) with
\(p=1\bmod8\), as certified below. On the product of
[antipodal shells](quadratic_line_radius_strip_singular_grid_cmspinwalk.md)
write \(n_p=p(p+(\frac{-10}p))/2,\ n=\prod n_p<2^{91h}\).
Let \(A(P)\) be the midpoint state. Let \(B(S)\) be the product
of the content axes pulled back through the fixed suffix and \(S\).
Each is a single state in the product quotient. At any \(p\),
\[
            A_p(P)=B_p(S)\quad\Longleftrightarrow\quad
                             p\mid\text{content}(PS).
\]
Every retained word has unequal endpoints at every chosen prime.

Suppose a witness set of words has probability \(w\) under uniform
free signs, and any specified pair of endpoint states contains
probability at most \(b/n^2\) of witnesses. At each prime choose
two distinct states uniformly in order, and independently across
primes. Index rows by strings \(\sigma\in\{0,1\}^h\) selecting one
of the two states per prime for \(A\). Index columns by the same
strings, using the **opposite** choice for \(B\). Every off-diagonal
block has a forced common prime. The expected witness mass in the
diagonal blocks is
\[
        w\,2^h\prod_p\frac1{n_p(n_p-1)}>w\,2^h/n^2 .
\]
Some choice therefore has more than \(2^h w/b\) occupied diagonal
blocks. Choose one witness row and column from each. This construction
uses common divisors above even TF45. Other divisors and the sieve
are already checked on the chosen diagonal.

### Endpoint cap in one prescribed slice

For fixed endpoint states \(\alpha,\beta\), their joint event
is a matrix coefficient of the product on two copies of the shell.
The first half moves the seed to \(\alpha\) on copy one. The second
moves \(\beta\) to the inverse fixed-suffix axis on copy two.
This uses forward steps on each copy. With no log restriction the
matrix coefficient differs from \(1/n^2\) by at most \(C_{|P|}+C_{|S|}\)
from [the ordinary walk](quadratic_line_radius_strip_singular_grid_cmspinwalk.md).
The sign-weighted term is at most \(C_{|P|}C_{|S|}\), by independence
of the two halves. The [panel estimate](quadratic_line_radius_strip_singular_grid_cmspinpanels.md)
applies to these position-dependent permutation matrices. Multiplying
the probability including the prescribed log by \(2^m\), the remaining
error is at most \(2^{(3m-r)/2}\). In both rows of (1)
\[
       (r-3m)/2\ge182h+150,\qquad
       \max(C_{|P|},C_{|S|})<2^{-40000000}.
\]
Thus \(b=1.01\cdot2^{-m}\) suffices. The
[survival bound](quadratic_line_radius_strip_singular_grid_cmspinrough.md)
and the normalized slice mass give \(w>.053\cdot2^{-m}\) with
all retained words as witnesses. This proves the original column.

### Folding any two internal signs

Let \(D\) flip the two chosen bits. First retain only witnesses
with \(Y(w\mathbin{\rm xor}D)\ne Y(w)\bmod8\). Their mass exceeds
\(.026\cdot2^{-m}\) by the [screened response bound](quadratic_line_radius_strip_singular_grid_cmspinrough.md).
Do the construction with these witnesses. Keep a largest subfamily
agreeing on the two bits, the last two bits of \(P\), and both
\[
      Y(P,S_0),\qquad Y(P\mathbin{\rm xor}D_P,S_0)\pmod8
\]
for one reference second half \(S_0\). This costs at most ten bits.
By the [minor identity](quadratic_line_radius_strip_singular_grid_cmfivecut.md)
the difference between two first halves sharing their last two
signs is constant modulo eight as the second half varies. Hence
on every cross \(P_i,S_j\) the original and doubly flipped logs
modulo eight equal the corresponding logs on diagonal \(j\).
The double flip always fails the target. Each single flip fails
the first digit. Thus only the original assignment can contribute
in the four-term sum on the entire submatrix. The frozen bit values
also ensure the selected rows and columns remain distinct after
deletion. This proves the second column of (1).

## A balanced cut in any sign ordering

For \(2\le m\le32\), partition the \(r\) signs into any two groups
of sizes differing by at most one. Without summing over internal
signs, the same unit minor construction gives size **greater than
\(2^{70-m}\)** at this cut. Use \(h=75\) of the certified primes.

Split time into its original two halves. Of the two arbitrary groups
call the one with more signs in the first half red, breaking a tie
either way. Leave red signs free in the first half and blue signs
free in the second. Each half has at least \(\lfloor r/4\rfloor\)
free signs. Freeze the others uniformly. To justify an endpoint cap
after this restriction, let \(p_F(x)\) be the distribution of the
endpoint in one half given its frozen signs \(F\). We claim
\[
       \mathbb E_F\sum_x (p_F(x)-1/n)^2
                           <\sqrt n\,2^{-10317}.                    \tag{2}
\]

On the mean-zero shell space \(V\) use the ordinary permutation
representation \(\rho\) of the common parity extension from
[the walk proof](quadratic_line_radius_strip_singular_grid_cmspinwalk.md).
Two independent completions with the same frozen signs have step
operator \(A\) on \(V\otimes V\) at a frozen position, the average
of the diagonal action. At a free position they have step \(CA\),
where \(C=(I+\rho(\tau)\otimes I)/2\) and \(\tau\) is the involution
exchanging the two letters by left multiplication. For the inverse
half use adjoints with the order reversed. Let \(E\) project to the
invariants of the diagonal action. The regular walk gives
\(\|A^j-E\|\le C_j\), since every nontrivial irreducible occurs in
the regular representation.

In each irreducible constituent of \(V\) the plus eigenspace of
\(\rho(\tau)\) has dimension at most two thirds of the total.
Otherwise the intersection of three translates of that eigenspace
by successive inverse powers of \(\rho(e)\) would be nonzero.
On that vector the first three steps
\((I+\rho(\tau))\rho(e)/2\) would preserve norm, contradicting
\(C_3<1\). There is no trivial constituent by transitivity.
In a tensor product of two irreducibles a diagonal invariant exists
only for dual factors. On its unit vector the squared norm after
\(C\) equals the plus dimension fraction, by the normalized identity
matrix description of that vector. Thus \(\|CE\|^2\le2/3\).

Any eight-step block ending at a free sign has squared norm at most
\(359/360\). Indeed \(C_8^2<.207\), so
\[
  \|CA^8\|^2\le C_8^2+(1-C_8^2)\|CE\|^2<.858^2
\]
by testing the adjoint. If a unit input loses squared norm \(\delta\)
over the actual eight steps, the sum of squared lengths discarded by
all intervening orthogonal projections is at most \(\delta\). Removing
the first seven possible projections, by telescoping along the actual
states and using contractivity, gives
\(\sqrt{1-\delta}\le .858+\sqrt{7\delta}\).
At \(\delta\le1/360\) the right side is below .998 and the left
side above it, which is impossible.

Greedily taking blocks from the last free position backward gives
at least 5,200,000 disjoint blocks in each half. The product norm is
at most \((359/360)^{5200000/2}<2^{-10317}\) using \(\log 2<.7\).
Apply this to two copies of the centered point mass at the initial
state in counting norm. Contract against the diagonal indicator,
of norm \(\sqrt n\). Conditional independence of the copies given
\(F\) proves (2).

For \(p>17/(16n)\), one has \(p\le272n(p-1/n)^2\). On averaging
over frozen and free signs the probability of reaching such a heavy
endpoint in either half is below \(544 n^{3/2}2^{-10317}<2^{-69}\).
Discard these words. Since \(m\le32\), some frozen assignment
retains witness probability above \(.05\cdot2^{-m}\) on its
remaining free signs. Each pair of light endpoints has probability
at most \((17/16)^2/n^2\) by independence between the halves.
The diagonal construction proves the claimed bound, with rows now
restricted to the first group and columns to the second.

## Small checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinlowcarry.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinlowcarry.py)
found 512 distinct \(p=k2^{24}+1\) from 35,186,368,577,537 through
35,711,730,319,361 with \(k<2^{24}\) odd and
\(3^{(p-1)/2}=-1\bmod p\). Every prime divisor must be one modulo
\(2^{24}\), proving primality. The small-word checks compared
43,520 axis tests at seven and 17. With the trial cutoff below seven,
496 reversed pairs had 992 off-diagonal hits before content selection.
After requiring both witness responses, 277 minors passed all 1,108
folded entries, including pairs on each side and straddling the cut.
Omitting that response requirement admitted 240 extra diagonal terms.
The first run tested it on only one of the two witnesses and caught
the missing check. All 254 shared-sign collision counts agreed with
direct conditional enumeration. Forcing independence at the frozen
positions changed 247. The three timed runs including the stopped
check used **.25 M4 CPU seconds**, .29 summed wall, peak RSS
33,193,984 bytes. The high-dimensional bounds use the analytic
estimates above. No production sign table was constructed.
