# A signed binary witness for every composite Mersenne input

If \(N=2^{337223773}-1\) is composite, there is a sum of at most
**53,382,364 signed powers of two** with a proper nontrivial gcd with
\(N\). The positions may be taken cyclically nonadjacent. A shorter
version with **1,739,028 terms** suffices for any prime divisor below
\(2^{9617859}\). That second cutoff is the depth at which a hypothetical
free sieve would leave 13 full tests for 50% odds in the
[extrapolated density model](hybrid.md).

These are existence bounds. The two-list evaluation below still needs
more than \(2^{125669342}\) entries in its larger list for primality,
or \(2^{8721884}\) for the shorter screen. Enumerating more signed
patterns becomes impractical long before reaching either cutoff.

## Counting words

Let \(p\) be an odd prime, \(N=2^p-1\), and
\(x=\sum_{i=0}^{p-1}d_i2^i\bmod N\) with \(d_i\in\{-1,0,1\}\).
Forbid adjacent nonzero digits, including the edge between \(p-1\)
and 0. The weight counts nonzero digits. There are

\[
 W_t=2^t\frac{p}{p-t}\binom{p-t}{t}
\]

words of weight \(t\). For \(t>0\), mark one occupied site, choose
its position and the lengths of the \(t\) positive gaps of zeros
summing to \(p-t\), assign signs and divide by \(t\).
The total including weight zero is the trace of
\(\left(\begin{smallmatrix}1&2\\1&0\end{smallmatrix}\right)^p\),
equal to \(2^p+(-1)^p=N\).

All words have distinct residues. For two congruent words rotate
position \(i\) into the units place. The integer difference divided
by \(N\) is a carry \(c_i\in\{-1,0,1\}\), and
\(d_i-d'_i=2c_{i+1}-c_i\). A zero carry cannot become nonzero.
That would require opposite nonzero digits followed by two zero
digits, violating the next equation. Nonzero carries cannot switch
signs. If all are nonzero, exactly one digit at each site is nonzero,
forcing the two words to alternate around an odd cycle. Thus the
carries all vanish.

The cyclic expansion uses the fewest signed powers, even allowing
repetitions. First, ordinary nonadjacent form is minimal on integers.
In a shortest expansion cancel opposites and carry equal pairs. The
minimum weight \(w\) then satisfies \(w(2a)=w(a)\) and
\(w(2a+1)=1+\min(w(a),w(a+1))\). The even choice among \(a,a+1\)
is optimal by these recurrences and \(|w(b+1)-w(b)|\le1\).
This gives the ordinary nonadjacent digits by successive halving,
with negative inputs handled by negation.

If a cyclic word of integer value \(v\) and weight \(s\) has a competing
expression of value \(v+\ell N\) using \(u\) terms, repeat both \(k\)
times in blocks of \(p\) digits. The first is still ordinary nonadjacent.
The discrepancy is \(\ell(2^{kp}-1)\), correctable with at most
\(2|\ell|\) terms. Thus \(ks\le ku+2|\ell|\) for every \(k\).

## Saving terms by averaging over collisions

If \(q\mid N\) is prime and \(W_t>q\), two different words agree
modulo \(q\). Their difference gives a nonzero residue modulo \(N\)
of weight at most \(2t\). When many words agree, a shorter witness
is guaranteed.

Take \(n\ge2\) such words in one class, \(t<p/2\).
Write \(m_{i,s}\) for the number with sign \(s=\pm1\) at site \(i\),
and \(m_i=m_{i,+}+m_{i,-}\). Over all ordered pairs including the
diagonal, the total count of unequal digits is
\[
 2n^2t-\sum_i m_i^2-\sum_{i,s}m_{i,s}^2.
\]
Each disagreement costs one signed power at most, since opposite
digits at the same site give a single carry.

When the first word has sign \(s\) at \(i\) and the second has the
same sign at \(i+1\), nonadjacency gives opposite singleton terms in
the difference at those two sites. Merge them using
\(2^{i+1}-2^i=2^i\), including wraparound modulo \(N\).
The reversed assignment gives the same saving. The graph of eligible
edges for a fixed ordered pair is a union of paths since at most
\(2t<p\) vertices occur. A matching takes at least half of the edges.
The total saving is therefore at least \(\sum_{i,s}m_{i,s}m_{i+1,s}\).
By Cauchy–Schwarz,

\[
 \sum_i m_i^2\ge(n t)^2/p,\qquad
 \sum_{i,s}(m_{i,s}^2+m_{i,s}m_{i+1,s})
 =\tfrac12\sum_{i,s}(m_{i,s}+m_{i+1,s})^2\ge(nt)^2/p .
\]

Dividing by the \(n(n-1)\) off-diagonal pairs yields a witness of
weight at most

\[
 \boxed{\left\lfloor \frac{2t(p-t)n}{p(n-1)}\right\rfloor.}
\]

For a composite, some prime \(q\le\sqrt N<2^{p/2}\) exists. Use
\(n=\lfloor W_t/2^{p/2}\rfloor\). For the screening case substitute
\(2^{9617859}\) for \(2^{p/2}\).

| Target | \(t\) | Guaranteed class size used | Witness weight bound |
| --- | ---: | ---: | ---: |
| Screen | 871,768 | 400,709,181 | 1,739,028 |
| Primality | 29,223,698 | 98,379,597 | 53,382,364 |

The code selects the first \(t\) giving more than \(2^{26}\) times
the target in words on the initial increasing part of the sequence.
The screen's bit depth is
\(\lceil1+83\cdot2231746.1413538274(1-2^{-1/13})\rceil\).
This uses an unlimited, independent list of equally screened
candidates and the original P−1 credit. It gives away the entire
screening cost. The witness arguments themselves use no prior.

## Two exact evaluations

For a weight limit \(2h\), take all cyclic words of weights 1 through
\(h\), modulo rotation and overall sign. The orbit has \(2p\) elements
since \(p\) is prime and the word is nonconstant. Take one
representative \(x_j\) per orbit and form

\[
 F(T)=\prod_j(T-x_j^{2p})\bmod N,\quad
 D=F(0)\prod_j F'(x_j^{2p})\bmod N .
\]

Every \(q\mid N\) prime has \(\operatorname{ord}_q(2)=p\).
The \(2p\)-th roots of unity modulo \(q\) are exactly
\(\pm 2^i\). Thus \(q\mid D\) when a word is zero modulo \(q\) or
two different orbits collide modulo \(q\) after sign and rotation.
Either event gives a nonzero residue modulo \(N\) of weight at most
\(2h\) divisible by \(q\). Conversely, split the occupied positions
of such a word into two sets of size at most \(h\) and write it as
a difference. If the two nonempty words come from the same orbit,
their ratio of signs and rotations is distinct from one modulo \(q\),
so they must both vanish modulo \(q\). A zero summand is handled
by \(F(0)\). This proves the equivalence.

For the second test set \(m=\lfloor p/2\rfloor\). Form positive
ordinary nonadjacent values \(a\) on \(m\) bits and positive values
\(b\) on \(p-m\) bits shifted left by \(m\), each half of weight at
most \(h\). A sliding window of \(m\) bits on a cyclic word of weight
\(s\le2h\) changes its count by at most one per move. The average
\(ms/p\) lies within one of \(\lfloor s/2\rfloor\), hence that count
is attained. Rotate there. Both halves now have weight at most \(h\).
Thus test the gcd with

\[
 \left(\prod_a a\right)\left(\prod_b b\right)
 \prod_b P(b^2),\qquad P(T)=\prod_a(T-a^2).
\]

Every pair tests both \(b-a\) and \(b+a\). Even a pair with adjacent
digits across a cut represents at most \(2h\) terms. Its magnitude
is nonzero and below \(N\), since \(0<a<2^m\le b\) and a full run
of identical nonzero digits is impossible. The two gcds have the
same prime support. A gcd of \(N\) also proves compositeness, since
no individual factor vanishes modulo \(N\). A gcd of one proves
primality when \(2h\) meets the full witness bound.

## Can the products fit the budget?

For the 53 [archived factors](orbit_product.json) above \(2^{84}\),
the first exact weight with \(W_t>q\) is 3 in six cases, 4 in 45,
and 5 in two. This is a guaranteed coverage calculation. At the
reference exponent weight three alone has **75,813,246,694,227,728**
orbits, before processing a single degree-four or degree-five case.

On \(L\) bits the positive half-list has size
\(\sum_{j=1}^h 2^{j-1}\binom{L-j+1}j\). The code bounds this between
the last term and its backwards geometric majorant. Any two lists
representing **every** weight-\(2h\) residue by one entry from each,
allowing either sign and rotation, need at least \(W_{2h}/(4p)\)
pairs. Each pair covers at most two sign-and-rotation orbits. Count
zero as an available entry for this lower bound.

| Target | Floor of log₂ of larger positive list | Floor of log₂ of lower bound on larger list including zero |
| --- | ---: | ---: |
| Screen | 8,721,884 | 8,721,875 |
| Primality | 125,669,342 | 125,669,334 |

A smaller hitting set specific to actual divisors or an implicit
evaluation could avoid covering every word. The explicit lists
are prohibitive even granting fast multipoint evaluation.

## Controls

[Implementation](sparse_witness.py) · [Results](sparse_witness.json)

Breadth-first search with all signed powers confirmed minimum weights
on 10,914 residues. Direct enumeration checked the collision inequality
on 507,495 unordered pairs in 750 classes. The two products and direct
word enumeration agreed on the prime support in 21 cases. Eleven
complete tests through \(p=41\) agreed with FLINT primality, including
three composites returning the entire modulus as gcd. At \(p=23,h=2\)
the product recovered the factor 47. Large counts use 192-bit Arb
intervals and exact integer comparisons. Replaying the controls and
size calculations took 0.92 seconds on one low-priority Apple M4
thread after Python imports.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B sparse_witness.py
