# Removing the loop over divisor sizes by rounding

One of the [5,438,811 requested moments](proth_eta_erasure.md) can be
obtained from **64 sums** over modular inverses, or **one sum**
with wider integers. The same sums cover
every size of divisor at once. They use nonnegative dyadic numbers
with very different exponents. A rigorous bound allows an absolute
error of \(1/4\) on the combined result. I tested the rounding on
four complete small graphs and 8,592 distinct prize-size pairs.

Computing each inverse sum efficiently remains open. The 64 counts
refer to formulas, not arithmetic operations. A direct Fourier
implementation would face severe cancellation.
[Arithmetic checks](proth_eta_radix.py) · [Finite-field obstruction](proth_eta_laurent.md)

## Two functions of one argument

Use \(m=332192807,\ W=2^m,\ Y=2^{30},\ T=2^{26},\ N=65075262,\ C=3WN\),
\(p=469762049\). As in the [decoder](proth_eta_erasure.md), both operands
have no prime factor through \(Y\). Use the inverse graph
\[
 Y<a<2^{166096418},\quad Y<b<W,\quad ab=1\bmod W,\quad ab=2\bmod3.
\]
Initially include every such pair, even beyond the desired product
bound. Use \(i=\lfloor\log_2 a\rfloor\), \(r=\lfloor a/2^{i-5}\rfloor\)
and \(A=r2^{i-5}\). Split by the 32 values of \(r\) and by the two
nonzero residues of \(a\bmod3\), taking the opposite residue for \(b\).

Let \(R=2^K\), with \(K\) specified below. In one split define
\[
 \begin{aligned}
 f(a)&=[w_{d(a)}a^j]_p R^{-i},&
 g(b)&=[b^j]_p R^{\lfloor\log_2(32C/(rb))\rfloor},
 \end{aligned}
\]
where brackets give integer residues in \([0,p)\) and the band index
is \(d(a)=\lfloor\log_2(i/30)\rfloor\). Set the functions to zero
outside their respective supports. Now form
\[
 Z_j=\sum_{\text{64 splits}}\sum_{a\text{ odd}\bmod W}
              f(a)g(a^{-1}\bmod W)=\sum_{\ell}c_\ell R^\ell.
\]
Each term lies at
\[
 \ell=\left\lfloor\log_2\frac{C}{Ab}\right\rfloor.
\]
Thus the retained terms \(Ab\le C\) have precisely \(\ell\ge0\).
The two functions impose this cutoff by their product exponents.
They need no explicit loop over 166,096,388 different bit lengths.

The weights may be taken as in the original method. Alternatively
fix \(w_0=1\) and sample the other 22 independently and uniformly.
If a composite has any nonzero coefficient of these random weights
it passes with probability \(1/p\). Otherwise its smallest factor
must be in band zero by the [smallest-factor argument](proth_eta_moments.md),
so it fails deterministically. This variant also preserves every prime.

## A deterministic precision bound

Every pair has \(ab=1+Wh\), where \(h=2\bmod3\). For slot
\(\ell\) put \(s=\max(0,-\ell)\). Then
\[
 ab < (33/32)\,Ab\le(33/32)\,2^s C\le 3T\,2^s W .
\]
There are at most \(2^{26+s}\) permitted values of \(h\). For each,
the number of pairs is at most the number of divisors of \(1+Wh\).
Every prime factor exceeds \(2^{30}\). Counting prime factors with
multiplicity gives
\[
 \tau(1+Wh)\le 2^{\Omega(1+Wh)}
 \le 2^{\lfloor(m+28+s)/30\rfloor}\le 2^{11073094+s}.
\]
Since each product of residue weights is below \(p^2<2^{58}\),
\[
        0\le c_\ell<2^{11073178+2s}.
\]
For \(\ell\ge0\) the [trial mask](proth_eta_erasure.md) applies.
Its first label is 9, so \(h\ge29\). Hence
\(C/(Ab)<3T/29<2^{23}\), and \(\ell\le22\).

Take **\(K=11073184\)**. Nonnegative slots fit in one base-\(R\)
digit apiece. All negative slots together have value less than
\[
 \sum_{s=1}^{\infty}2^{11073178+2s-Ks}
    =\frac{2^{-4}}{1-2^{2-K}}<\frac18.
\]
Round a value of \(Z_j\) accurate to absolute error \(1/4\) to the
nearest integer, then add its base-\(R\) digits modulo \(p\). This
recovers \(S_j\) exactly. The integer occupies at most **254,683,232
bits**, or about 30.36 MiB.

A formal version uses \(z^i\) and \(z^{27-\lfloor\log_2(32C/(rb))\rfloor}\)
over \(\mathbf F_p\) instead. Every inverse pair then has degree
\(e=27-\ell\ge0\). Retain degrees through 27 and evaluate at one.
Before pairing, the two functions can include negative powers.
[Scalar substitutions](proth_eta_laurent.md) cannot implement this
projection for arbitrary edge weights with only a few finite-field
queries.

## Reducing precision with one shared bound

A single certified upper bound \(U\) on the unweighted sum
\[
                  M=\sum_{\text{all graph pairs}}4^\ell
\]
works for every \(j\) and all choices of band weights. Choose any
\(R=2^K>32p^2U\) with \(R\ge4\). Each nonnegative slot has
\(c_\ell\le p^2 U\). On negative slots,
\(R^\ell\le(4/R)4^\ell\), so their contribution is below \(1/8\).
The same rounding rule works. An upper bound for a subset certifies
only that subset. Obtaining a tight bound for the whole graph is
another inverse-sum problem.

## Packing all the classes in one sum

Index the possible lower endpoints by \(I=32i+r-32\), so
\(A_I=r2^{i-5}\) and \(A_{I+32}=2A_I\). For the first operand use
its usual index \(I(a)\). For the second use
\(J(b)=\max\{k:A_k b\le C\}\), allowing all bit lengths in that
index. Now drop the class and residue splits. Keep both roughness
tests and the inverse condition. In place of the two exponents of
\(R\) above, use
\[
      -2I(a)-[a=2\bmod3],\qquad 2J(b)+[b=1\bmod3].
\]
The slot is even precisely when the residues are opposite. In
that case it is nonnegative exactly when \(A_{I(a)}b\le C\).
Round once and add just the even digits.

For a slot \(e\) put \(s=\max(0,-e)\). Then \(I\le J+s\),
so \(A_I b\le 2^s C\). Allow \(2^{28+s}\) values of \(h\)
to include the additional residue classes. Increasing \(K\)
by two to **11,073,186** gives the same tail bound. Any nonnegative
slot has \(h\ge2\), since \(h=1\) gives a multiple of 3. Hence
\(C/(A_I b)<2^{27}\), which implies \(J-I<32\cdot27\).
The largest slot is at most 1,727. For a nonnegative even slot,
the stronger \(h\ge29\) gives \(e\le1470\). The worst-case integer
can occupy 19,134,465,408 bits. The reduction in the number of
sums comes with a larger precision requirement.

### Four intervals per bit length

For a smaller packed integer, take just the four leading values
\(32,38,45,54\) in increasing order within each bit length.
The next boundary is always at most \(6/5\) times the previous
one, including the transition from 54 to 64. Use \(I=4i+k\)
where \(k=0,1,2,3\) is the position of the lower boundary, and
replace \(N\) by \(N'=\lfloor5T/6\rfloor=55924053\) throughout
the cutoff. Now \(A_{I+4}=2A_I\). All retained labels still lie
in the same trial support because
\((6/5)3N'\le3T\). Every eligible label below \(N'\) still has
full coverage. The count of slots drops to **216**, with
2,391,808,176 bits in the worst case. Splitting by leading
value and residue instead takes eight sums of 23 digits each.

The current mask contains 4,524,306 eligible targets below \(N'\).
The same [model](proth_eta_erasure.md) gives a **51.26%** discovery
floor after uniform selection, versus **56.61%** for 32 intervals.
The first interval's verified factors are valid for either choice.
The complete moments depend on the chosen boundaries. Use
`--four-moments PATH` in the decoder for this version.

## Cost of Fourier cancellation

Use the original \(g\) and \(w_0=1\). In the split \(r=32,\ a=1\bmod3\),
take the primes \(a_0=1073741827,\ b_0=1073741831\). They meet their
respective one-variable support conditions. They are not an inverse
pair. Their exponents are \(-30\) and \(m-3\). The
[double Fourier expansion](proth_eta_traces.md) with real inputs
and complex roots has zero-frequency contribution
\[
 \frac{(\sum f)(\sum g)}{2W}\ \ge\
 \frac{R^{m-33}}{2W}=2^{3678431377779608}
\]
at the deterministic precision above. The entire answer is below
\(R^{23}\). Bounding independent errors term by term therefore
requires enormous precision even for the constant term.

There is a related bound on total absolute magnitude. Translate
\(f\) by \(1-a_0\) and \(g\) by \(1-b_0\) modulo \(W\) so that their
old values at \(a_0,b_0\) occur together at \(x=x^{-1}=1\). The
shifts are even. They preserve nonnegativity on the odd residues
and multiply the Fourier terms by unit phases. The triangle
inequality on the translated sum forces the original sum of
magnitudes to be at least \(R^{m-33}\). This also holds for arbitrary
changes of the function values at even indices.

One can clip the exponent of \(g\) above at \(166096417\), the
largest possible \(i\). Only nonnegative slots move, and they stay
nonnegative. The total number of retained pairs obeys the same
bound used for one slot, so rounding remains valid. The translated
lower bound becomes \(R^{166096417-30}\). These bounds concern
termwise numerical evaluation. Exact cancellation remains open.

## Replays

The [script](proth_eta_radix.py) uses exact dyadic arithmetic,
checks rounding at both error endpoints and compares 19 exponents
with direct factorization for each graph. The four cases used
134, 1,837, 1,318 and 477 pairs respectively. Of these, 131, 1,829,
1,243 and 461 pairs occurred in the discarded tail. The measured
upper sums allowed 66, 71, 73 and 75 bits per slot. A separate
implementation checked 80 moments on four further small examples,
including both choices of exponent for \(g\).

The one-sum replay also includes the other residue classes, giving
268, 3,685, 2,652 and 970 pairs. All 76 moment comparisons passed
with each of the two boundary choices. For these enumerated graphs
the total edge count bounds each slot count as well as the total
number of tail terms, so the replay uses that number in place of
the upper mass in choosing \(R\).

Combining the [first interval](proth_eta_erasure.md) with the
[700 archived witnesses](proth_eta_poles.md) gives 8,592 distinct
pairs. The two archives overlap on 29 labels and 28 pairs. At
label 13,566,674 the different witnesses are 1,166,130,817 and
1,077,271,849. The combined set has 8,577 retained pairs and 15
negative slots counted with multiplicity. Here \(U=289339348\)
suffices, giving **91 bits per slot**. All 19 comparisons matched.

For these 31-bit \(a\), the replay computes the exponent from
\(3Na/(Ah)\), subtracting one from its floor logarithm at an exact
power of two. Indeed the true denominator is \(A(h+1/W)\). The
largest relevant power of two is at most \(2^{22}\), the smallest
at least \(1/2\), and the change \(2^{22}A/W\) is less than \(1/2\).
Thus the perturbation can affect only exact equality.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_radix.py
~~~
