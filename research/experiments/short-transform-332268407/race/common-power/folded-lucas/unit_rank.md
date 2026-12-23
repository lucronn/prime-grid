# Can a small binary recurrence evaluate the Jacobi screen?

The [one-bit criterion](../folded-jacobi/proof.md) for \(n=7\bmod 24\)
without proper prime powers uses the sum of
\(\chi_n(x-1)^2\chi_n(x)\chi_n(x+1)\) modulo four, where
\(\chi_n\) is the Jacobi symbol. A binary matrix product that gives
the summand for each \(x\) could sum the entire range by replacing
each pair of digit matrices by their sum. Unlike the two-state
[carry calculation](interference.md), any exact construction of
this form on a composite survivor needs a large width.

| Composite input with the indicated trial screen | Single unit flag | Three shifted unit flags multiplied |
| --- | ---: | ---: |
| \(2^{337223773}-1\), 84 bits | \(2^{83}\) | 3,223,802,185,639,011,132,549,802 |
| [Riesel block](proof.md), 27 bits | \(2^{26}\) | 22,369,621 |

These are lower bounds on the number of coordinates at a digit boundary.
They apply to an ordinary product of input-bit matrices read from one
end to the other, with arbitrary position-dependent entries, including
integer matrices evaluated modulo four. They allow precomputation specific
to the candidate. A method working only with the final aggregate or a
different digit order needs separate analysis.

## A full-rank submatrix

Modulo two the Jacobi symbol is the unit flag
\(U(x)=[\gcd(x,n)=1]\). The shifted summand reduces to
\(U(x-1)U(x)U(x+1)\). For any power of two \(H\), split the binary
digits into a prefix \(i\) and a suffix \(j\) of \(\log_2 H\) bits,
so \(x=iH+j\). A matrix product of width \(W\) at this split factors
the table through \(W\) coordinates. Its rank over \(\mathbf F_2\)
cannot exceed \(W\). This also applies after reducing integer or
modulo-four matrix entries modulo two.

Let \(n\) be odd with at least two distinct prime divisors. Write
\(q<r\) for the largest two, \(D=\operatorname{rad}(n)/(qr)\), and
suppose \(2H\le q\). Choose the least nonnegative \(i_0\) with
\(i_0 H=1\bmod D\), taking zero if \(D=1\). Use prefixes

\[
 i=i_0+tD,\qquad 0\le t<q+r .
\]

All entries are below \(n\) since \(HD(q+r)\le Dqr\le n\).
Keep suffixes \(j\) for which \(\gcd(j+1,D)=1\).
For each retained suffix no smaller prime can divide \(iH+j\).

Consider any collection of pairwise disjoint, nonempty sets of
retained suffixes. Each column in the new matrix is the product of
the unit flags at all suffixes in one set. This allows singleton
columns and disjoint triples. **All these columns are linearly
independent**, as are their complements.

First subtract the product from one to obtain a hit flag. Suppose
there is a nonempty collection of columns with zero sum over
\(\mathbf F_2\), and let \(S\) be the union of their suffixes.
In any row each of \(q,r\) can hit at most one suffix, because
both exceed \(H\). If exactly one of the primes hits \(S\), exactly
one selected column is one. Thus on every row the event that \(q\)
hits \(S\) must agree with the event that \(r\) hits \(S\).

The two events are periodic in \(t\) with periods \(q\) and \(r\).
Over one period the first occurs \(|S|\) times, since \(DH\) is
invertible modulo \(q\). For every \(0\le t<q\), compare \(t\)
and \(t+r\). Agreement forces the first event to be invariant under
adding \(r\bmod q\), so it must be constant. This contradicts
\(0<|S|\le H<q\).

To pass back to unit columns, let \(m\le H\) be the number of all
suffixes used. In \(q+r=2q+(r-q)\) rows, the number with a \(q\)-hit
is at most \(2m+r-q\). The number with an \(r\)-hit is at most
\(2m\), since \(q+r<2r\). Their sum is below \(q+r\) because
\(2m\le2H<q\). Thus some row has every unit column equal to one.
Any zero sum must involve evenly many columns and would therefore
also vanish for the hit flags. This proves independence.

## Application

With every prime divisor exceeding \(2^B\), take \(H=2^{B-1}\).
Every suffix is retained. Singletons yield rank \(H\), the largest
possible for that cut. For the shifted test use middle digits
\(j=1,4,7,\ldots\) with \(j+1<H\). The disjoint triples give rank at
least \(\lfloor H/3\rfloor\). The same bounds apply to a method
reading the bits in the opposite direction by transposition.

An odd Mersenne number \(2^p-1\), \(p\ge3\), cannot be a proper power.
Squares are excluded modulo eight. If \(n=b^e\) with odd \(e>1\),
\((b^e+1)/(b+1)\) is odd and greater than one and would divide \(2^p\).
The [Riesel prime-power exclusion](../folded-jacobi/proof.md) uses
the same argument with the short odd multiplier. Hence every composite
in either population has the two distinct factors required here.
The 84-bit Mersenne application assumes the [archived screening
record](../../broad-screen/ranking.json) is complete.

[Verification](unit_rank.py) computed binary ranks by elimination on
3,412 digit splits of 1,455 odd composites, including 358 with repeated
factors. It retained the admissible columns on 182 splits wider than
the smallest factor and checked 722 nonempty triple matrices. Direct
Jacobi computations checked 16,891 terms.
[Results](unit_rank.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B unit_rank.py
