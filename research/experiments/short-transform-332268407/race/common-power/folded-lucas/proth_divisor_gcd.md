# One implicit Jacobi test for a whole divisor family

The [Bernoulli count](proth_divisor_count.md) is positive exactly
when the [denominator ratio](proth_denominator.md) is greater than one.
A single Jacobi symbol with two succinct integer arguments tests
that condition with one-sided error below \(2^{-88}\). Both arguments
are specified by the exponent, the selected subproduct and three
random integers. They use no list of individual candidates.

The computation passed all 11 small selection runs. **The cost of
the symbol on the succinct inputs remains open.** The first expanded
argument of the initial test already occupies over
\(2^{332192984}\) bits. An ordinary gcd or Jacobi routine exceeds
the budget. The result changes the mathematical problem that an
accelerated method would have to solve. A [single short projection](proth_divisor_fold.md)
of the gcd would locate all the primes when there are at most four.
The [independent version](proth_divisor_group.md) uses shorter bases.
[Replay](proth_divisor_gcd.py)

## Arguments of the test

Write \(B=2^m,\ m=332192808,\ w\mid W\), where \(W\) is the
178-bit product of the first 27 primes congruent to one modulo six.
Put \(N=Bw,\ U=m+\operatorname{bitlength}(w)\), and
\[
 A=\frac{3^{N/2}+1}{2},\qquad F(x)=x^{N+1}-x,\qquad
 D=\prod_{\substack{h\mid w\\ 1+Bh\ {\rm prime}}}(1+Bh).
\]
The integer \(A\) is odd. Set \(k=23\). Independently sample
\(X,Y\) uniformly in \([0,H)\) and \(Z\) uniformly in \([0,K)\), with
\[
 H=2^{\lceil(3U+112)/2\rceil},\qquad K=2^{U+112}.
\]
Form
\[
 L=\sum_{i=0}^{k-1}\left(Z^i F(X+i)+Z^{i+k}F(Y+i)\right).
\]
At the first query the three random inputs have 498,289,535,
498,289,535 and 332,193,098 bits, about 166.1 decimal MB in total.
The formulas can be represented by repeated squaring without
writing out their values. Use the bit
\[
            \left[\left(\frac{L}{A}\right)=0\right].
\]
The symbol is Jacobi. A zero means that the gcd exceeds one.

A target prime \(p=1+Bh\) divides \(A\) by Euler's criterion,
since \((3/p)=-1\) and \(w/h\) is odd. It divides every value of
\(F\) by Fermat's theorem, including when the base itself is zero
modulo \(p\). Hence \(D\mid\gcd(A,L)\) deterministically. We bound
the probability that this gcd has any extra prime or multiplicity.

## Why other primes have index at least six

Fix a prime \(q\mid A\). The order of 3 modulo \(q\) has 2-part
exactly \(B\), so \(q\ge B+1\). Put
\[
 h=\gcd((q-1)/B,w),\qquad t=\frac{q-1}{Bh}.
\]
The subgroup of \(N\)-th roots of unity has size \(Bh\) and index
\(t\). The case \(t=1\) gives exactly a target prime. For odd \(t\)
the order forces 3 to be a nonsquare, so \(q\equiv2\bmod3\) and
\(t\equiv1\bmod6\). For even \(t\) it forces a square, so
\(q\equiv1\bmod3\) and \(t\equiv0\bmod6\). Here \(B,h\equiv1\bmod3\)
and \(q\equiv1\bmod4\). Thus every unwanted prime has \(t\ge6\).

There are fewer than \(2^U\) distinct primes dividing \(A\), since
\(\log_2 A<N<2^U\). Each pair \(h,t\) specifies at most one \(q\).
For each fixed \(h\), replacing the distinct \(t\)'s by the first
\(2^U\) positive integers gives the useful bound
\[
             R=\sum_{q\mid A,\ q\ {\rm prime}}\frac1q
                \le 2^{27-m}(1+U\log 2).
\]

## Two runs of consecutive bases

For a uniformly distributed residue \(x\bmod q\), the probability
that \(F(x+i)=0\) for \(0\le i<k\) is at most
\[
                         t^{-k}+k/\sqrt q+k/q.                 \tag{1}
\]
To see this, use a multiplicative character \(\chi\) of order \(t\).
Away from zero the subgroup indicator is
\(t^{-1}\sum_{a=0}^{t-1}\chi^a(x)\). Extend the trivial power by
one and the other powers by zero at zero. Expand the product of
the \(k\) shifted expressions. The trivial term contributes \(t^{-k}\).
Every other character sum has polynomial
\(\prod_i(X+i)^{a_i}\) with at most \(k\) distinct roots and some
exponent strictly between 0 and \(t\). By the Weil bound for
multiplicative character sums its absolute value is at most
\((k-1)\sqrt q\) before normalization. The shifts are distinct
since \(q>k\). Separately allow the \(k\) possible zero bases.
This is the standard multiplicative character estimate, for
example Lidl and Niederreiter, *Finite Fields*, theorem 5.41.

For \(q\le H\) the interval sampling increases the bound by at most
a factor two, since a single residue has probability at most
\(1/q+1/H\). The two runs are independent. Taking the square
\([2(t^{-k}+2k/\sqrt q)]^2\) and using
\((a+b)^2\le2(a^2+b^2)\), bounds the total probability that
**all coefficients** vanish at any unwanted \(q\le H\) by
\[
 8\cdot2^{27}\sum_{t=6}^\infty t^{-46} +32k^2 R
 \le 8\cdot2^{27}\,6^{-46}(1+6/45)+32k^2R.
\]
For \(q>H\) the \(H\) sampled integers are distinct modulo \(q\).
Even the first base in a run has at most \(N+1\) choices by the
degree of \(F\). The sum of the two-run probabilities is bounded
by \(2^U(2^U/H)^2\le2^{-112}\).

For any target prime \(p\), each of the \(p\) roots of \(F\bmod p\)
has a unique lift modulo \(p^2\). The derivative at zero is minus
one and at a nonzero root is \(N\bmod p\), a unit since \(p>W\)
and \(p\) is odd. The chance that \(F(X)\) alone vanishes modulo
\(p^2\) is at most \(1/p+p/H\). Summed over at most \(2^{27}\)
targets this is at most \(R+2^{27+U}/H\).

## Compressing the tests into one integer

If the coefficients do not all vanish modulo an unwanted \(q\),
the polynomial for \(L\) is nonzero modulo \(q\) and of degree at
most 45. For a target \(p\), divide all coefficients by \(p\)
before testing for an extra factor of \(p\). Again the polynomial
is nonzero unless the corresponding event above occurred. As \(Z\)
is independent of the runs, the total probability of accidental
cancellation is at most \(45(R+2^U/K)\). The combined upper bound,
rounded upward, is
\[
 8\cdot2^{27}\,6^{-46}(1+6/45)+93\cdot2^{-112}+2\cdot2^{-200}
      <2^{-88}.
\]
The [integer replay](proth_divisor_gcd.py) checks the margins.
Thus the equality \(\gcd(A,L)=D\) holds with the stated confidence.
Using just the zero bit, delete a prime from \(w\) whenever the
smaller family still has a positive test. As in the count proof,
a retained factor stays necessary after later deletions. With
fresh independent randomness per call, at most 28 adaptive calls
have total error below \(2^{-83}\). Requiring two zero answers
per positive decision gives an error below \(2^{-172}\) over the
whole selection. The final Proth test and independent verification
still decide whether the selected integer is a prime.

## Why the fast same-base gcd identities miss the target

The standard exponent gcd trick allows very large powers of 3
to be compared without expanding them. It treats many prime factors
as inseparable. Specifically partition the primes \(q\mid A\) by
the order \(Bg\) of 3, for \(g\mid w\). The whole block, including
multiplicities, is
\[
  C_g=\text{odd part of }\Phi_{Bg}(3)
      =\text{odd part of }\Phi_{2g}(3^{B/2}).
\]
Indeed \(3^{Bw/2}+1=\prod_{g\mid w}\Phi_{Bg}(3)\) and every odd
prime factor exceeds \(B>w\), so none divides \(Bw\). The roots of
the factors reduce to their exact orders in characteristic \(q\).
The blocks are pairwise coprime. Each has size at least
\((3^{B/2}-1)^{\varphi(2g)}/2\) from the distances to the complex
roots of unity and \(v_2(3^{Bw/2}+1)=1\). This exceeds the entire
possible prime product \(D<2^{U2^{27}}\).

Start from \(3^e\pm1\) with positive \(e<B^2/2\), powers of 2 and
3, and \(A\). Allow products, positive integer powers, exact
divisions, gcds and lcms. Within a block every starting valuation
is zero or the full valuation \(v_q(A)\). For \(3^e\pm1\) the
divisibility decision depends only on the order. When it holds,
\(Bg/2\mid e\), and \(q\nmid e\) because otherwise
\(e\ge(B/2)q>B^2/2\). Lifting the exponent gives the full valuation.
Each allowed operation preserves valuations proportional to
\(v_q(A)\) with a single integer multiplier throughout each block.
Consequently intersecting the result with \(A\) by gcd keeps
whole blocks. It cannot produce \(D>1\) exactly. The mixed-base
sum above escapes that limitation. Its efficient evaluation remains
the missing step.

## Checks

* Eleven small families at \(m=4,6,8,10\) gave zero through three
  primes. All 38 gcds matched the product from independent FLINT
  primality checks. Five runs also expanded the second argument
  directly and matched modular evaluation. All 11 adaptive runs
  using just Jacobi zero decisions gave an actual hit or correctly
  detected an empty family. Exact Bernoulli counts agreed.
* At \(m=8,\ w=91\), the returned factors were 257, 3329 and 23297.
  Three modular gcd calculations there took 1.74 seconds in one
  single-thread replay. The exponent was only 23,296.
* Exhaustive checks of consecutive runs at the unwanted primes
  193, 4993, 8513 and 19489 confirmed the local bounds. For 4993
  the first five run lengths left 833, 152, 37, 16 and 4 starting
  residues. Three small primes had exactly the predicted number
  of lifts. A deliberate bad polynomial weight recovered both 17
  and the extraneous 193 instead of just 17.
* Another 1,768 single-base gcds agreed with the order blocks.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_gcd.py
