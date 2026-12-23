# Can short power calculations read the unit-count decision?

For a 125-bit multiplier prime \(p_i\), the map
\(x\mapsto x^{p_i}\bmod P\) permutes the units exactly when
\(p_i\nmid\varphi(P)\). Noninjectivity would therefore answer the
[selection question](proth_divisor_channels.md). I tested two ways
to observe it. One looks for repeated outputs, the other for
correlations between Jacobi signs of shifted inputs and outputs.

Even allowing **160 million adaptive sign queries per draw** and
\(2^{32}\) fresh draws, the total variation distance from the
permutation control below is less than \(2^{-6096256}\).
This concerns an observer restricted to the specified symbols.
Full arithmetic on a known input or output, chosen inputs and
computations on the product itself are outside the argument.
[Small-field and numerical checks](proth_divisor_permutation.py)

## What changes at a prime label

Let \(P\) be a product of any subset of the 11,592,535 survivors.
Use the condition from the unit-count study that no proper prime
factor is 1 modulo any multiplier prime. The residue scan also gives
\(\gcd(P,w)=1\). By CRT the group of units is a product of cyclic
groups of orders \(r^{a-1}(r-1)\) for \(r^a\parallel P\).
At a prime label \(r=1+2^m h_j\) containing bit \(i\), the kernel
of the power map has size \(p_i\). Every other component has
trivial kernel for this map. Thus each output in the image has
the same number of preimages, \(p_i^{e_i}\), where \(e_i\) is
the number of prime labels containing the bit.

Even the image at one affected prime has \((r-1)/p_i\ge 2^m\)
members. A collision on the entire product implies a collision at
that prime. On \(k\) independent uniform unit draws the probability
is at most \(\binom{k}{2}2^{-m}\). Reaching 50% by this route
requires **more than \(2^{166096408}\) draws**.

## An observer of all 26 maps together

On each draw pick one uniform random unit \(x\) modulo \(P\).
The observer can request Jacobi symbols modulo \(P\) of
\[
                x-b,\qquad y_i-a,\quad 0\le i<26,
\]
with arbitrary shifts. Each answer can influence the next choice.
The same \(x\) supplies all 26 outputs on a draw. Compare two
experiments with the same modulus.

* The ordinary experiment uses \(y_i=x^{p_i}\).
* The control keeps the same powers on every non-hit component. At
  each prime label it uses \(y_i=x^{k_i}\), where \(k_i\) are the
  26 distinct odd primes from 3 through 103. They are coprime to
  \(2^m h_j\), so every control map permutes the units.

The control is a mathematical comparison and assumes knowledge of
the hits. The observer sees the symbols, including zeros, and can
have fixed information common to both experiments. The result
limits extracting a distinction between the two sets of maps by
these observations. It leaves open the possibility of learning
the answer from the input description.

## One changed prime component

Change the exponents at a single hit \(r\), keeping all other
components fixed. Condition on the input at those other components
and on the observer's randomness. At \(r\) the input \(X\) is
uniform on \(\mathbf F_r^\times\). At a given decision-tree node,
the other components force either a zero response or a fixed sign
times a Legendre symbol \(\chi(f(X))\) with
\[
                 f(X)=X-b\quad\text{or}\quad X^{D_i}-a.
\]
Here the degrees \(D_i\) are either all \(p_i\) or all \(k_i\).
There are \(t\le160000000\) probes, so any product of factors on
a branch has degree below \(L=2^{153}\).

The product from **any subset of queries on a fixed branch** is a
square polynomial in one experiment exactly when it is a square
in the other. To see this, cancel pairs of identical factors after
reducing shifts modulo \(r\). Unshifted powers have the same parity
as \(X\). For the other factors the following facts apply.

* For \(a\ne0\) every \(X^{D_i}-a\) is separable. Distinct nonzero
  shifts with the same degree have disjoint roots. Fibers of two
  different degrees share at most one root, which must be rational
  over \(\mathbf F_r\). Indeed Bézout on their coprime degrees
  expresses that root as \(a^u b^v\).
* For a control degree there is exactly one rational root, hence
  there are nonrational roots that no other factor can cancel.
  For a real degree \(p_i>t\), even if all the roots are rational,
  the other factors cover at most \(t-1\) of them.

Thus any remaining nonzero output shift precludes a square in
both cases. With none left, the square condition only involves the
parities of the linear factors.

For a nonsquare product the standard multiplicative character sum
bound gives an absolute sum at most \((L-1)\sqrt r\) over the
field. Deleting \(X=0\) costs at most one. For a square product
the polynomial is monic, so its character is one except at at most
\(L\) roots. Every corresponding pair of moments therefore differs
by less than \(4L/\sqrt r\).
[Weil bound, Lidl and Niederreiter, Finite Fields, Theorem 5.41](https://doi.org/10.1017/CBO9780511525926)

## Adaptive queries and zeros

Replace a zero from the changed component by a fresh fair sign,
leaving deterministic zeros from other components alone. Up to
the first such replacement the two paths in this coupling agree.
There are fewer than \(2^t\) sign-query nodes, each with fewer
than \(2^{125}\) roots. In each experiment the probability of a
replacement is at most \(2^t 2^{125}/(r-1)\) by a union bound.

After this change a path with \(d\) sign answers has probability
\[
       2^{-d}\mathbb E_X\prod_{j=1}^d(1+\epsilon_j\chi(f_j(X))),
\]
where \(\epsilon_j\) includes the fixed sign from the other
components. The independent fair signs justify this expression
even when a query is repeated at a root. Expansion and the moment
bound give an absolute difference below \(4L/\sqrt r\) per path.
Summing over at most \(2^t\) paths and restoring zeros costs less
than \(2^{t+158}/\sqrt r\) in total variation.

The zero label is excluded. Hence
\(\sqrt r>2^{(m+124)/2}=2^{166096470}\).
There are fewer than \(2^{24}\) prime labels even if every survivor
were prime. Summing over these component changes and \(2^{32}\)
fresh draws, including adaptive choices based on earlier draws,
gives the claimed exponent
\[
          160000000+158+24+32-166096470=-6096256.
\]

## Checks

For \(P=17\cdot113\cdot177=340017\), direct enumeration found
207,872 units. Seventh powers had 29,696 outputs and eleventh powers
had all 207,872. Replacing the seventh power by the cube only at
113 gave a permutation. For seventh powers the total variation
distance from uniform units after retaining just eight low bits was
\(155/14848\). The separate local replay checked 29,784 character
moments at 113, including overlaps between the roots for different
degrees, for the two simultaneous pairs \((7,11)\) and \((3,5)\).

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_permutation.py
