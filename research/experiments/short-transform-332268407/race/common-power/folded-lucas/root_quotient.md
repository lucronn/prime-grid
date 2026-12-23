# Recovering a modular root from quotient bits

For the [shared full-width challenge](root_budget.md#one-shared-full-width-challenge-without-grh),
one binary square-root lift and a short quadratic recover **all odd
roots compatible with a predicted low quotient**. The last step checks
at most two integer candidates. A 192-bit approximation usually gives
one candidate immediately, with a rigorous fallback for every input.
The open step is predicting the quotient. One shared value has less
than \(2^{-111}\) chance of working at even two positions in the list.
[Replay](root_quotient.py) · [Checks and bounds](root_quotient.json)

Use \(Q=2^m,\ m=332192808,\ n=kQ-1,\ 2^{30}<k<2^{31}\) and a
uniform \((2m+222)\)-bit word \(S\). Undoing the square multiplier
\(k^2\) in the original test is valid since \(kQ=1\bmod n\).
The proposed data are a sign \(\sigma\in\{-1,1\}\) and \(P\) for
\[
  r^2=Y+nu,\qquad Y=\sigma S,\qquad 0<r<n,\quad r\ \text{odd},
  \qquad P=u\bmod H,\quad H=2^{m-s}.
\]
The integer \(u\) can be negative. The parameter \(s\) counts omitted
high bits of \(u\bmod Q\). For any nonzero root pair \(r,n-r\), one
member is odd. At a prime the sign and odd member are unique unless
\(S=0\bmod n\), which is checked directly with root zero. A verified
answer here gives \(kr\bmod n\) in the original test.

| \(s\) | Bits to predict after the sign | Slice precision | Probability of an extra candidate on a correct prime prediction |
| ---: | ---: | ---: | ---: |
| 0 | 332,192,805 | 128 | \(<2^{-59}\) |
| 0 | 332,192,805 | 192 | \(<2^{-123}\) |
| 32 | 332,192,773 | 192 | \(<2^{-59}\) |

These probabilities bound the joint event of a correct prediction
and an ambiguous slice over a fresh input. The exact fallback handles
that event. No independence of predictor and input is needed.

## A single lift covers all four branches

Write \(W=H/2,\ K=k2^{s+1}\), so \(n=KW-1\). Let \(b=32+s\)
and \(J=2^b>K\). The known low three bits of \(P\) are
\(Y-1\bmod8\), since an odd square is 1 modulo 8. Lift
\[
 x^2=Y-P\bmod H,\qquad x=1\bmod4,\quad 0<x<W .
\]
Start with \(x=1\) at precision \(a=3\). If \(x^2\equiv Y-P\bmod2^a\),
set \(h=\min(a-2,\log_2 H-a)\) and add
\[
 2^{a-1}\left(\frac{Y-P-x^2}{2^a}x^{-1}\bmod2^h\right).
\]
The square of the correction vanishes modulo \(2^{a+h}\), so each
step gains \(h\) bits. Only the low \(a+h\) bits of the target enter.
For two odd roots the difference and sum have one 2-adic valuation
equal to one, so one is divisible by \(W\). The chosen branch is
unique. One of \(r,-r\) therefore equals \(x+jW\) with
\(-K\le j<K\). Conversely \((x+jW)^2\equiv x^2\bmod H\) for every
integer \(j\).

Define
\[
 c=(x^2-Y+P)/W,\qquad A=2Kx,\qquad B=K(c-KP).
\]
Multiplying \((x+jW)^2-Y\) by \(K^2\) and reducing with
\(KW\equiv1\bmod n\) gives the exact test
\[
                       j^2+Aj+B=0\bmod n .
\]
Here \(K\) is a unit. Together with the lift and the range
\(0<|x+jW|<n\), this also verifies the quotient residue because
\(n\equiv-1\bmod H\).

## Finding the short part from two slices

Let \(L=2^t\) for the tabulated precision. The identities
\[
 A/n=(2x/W)(1+1/n),\qquad
 B/n=((x/W)^2-Y/W^2)(1+1/n)-KP/W
\]
permit estimates \(a/L,z/L\) with absolute errors below \(1/L\)
before forming the full square \(x^2\). Drop the \(1/n\) corrections.
Truncate \(x/W,Y/W^2\) down to \(t+4\) fractional bits and \(P/W\)
to \(t+4+b\) fractional bits. Round the resulting two expressions
to the nearest multiple of \(1/L\). Truncation costs at most
\(2/(16L)\) and \(4/(16L)\), respectively. Dropping the corrections
costs at most \(2/n\) and \((1+2^{224+2s})/n\), both below \(1/(4L)\).
The remaining rounding costs at most \(1/(2L)\).

For a true \(j\), the distance of \(aj+z\) to a multiple of \(L\)
is at most \(h=J+2\), since \(LJ^2/n<1\). Over a range of \(j\)
the number of hits is the sum of
\[
 \left\lfloor(aj+z+h)/L\right\rfloor-
 \left\lfloor(aj+z-h-1)/L\right\rfloor .
\]
The [Euclidean floor sums](../folded-lattice/check.py) skip empty
ranges and locate the first two hits by bisection. An empty range
rejects the prediction. One hit needs the exact test above. Two hits trigger
the following fallback, even if the strip includes billions of points.

### Exact centering, including zero linear term

Take \(D=16J\). The Euclidean algorithm finds \(1\le d\le D\)
and an integer \(e\) with \(|da-eL|\le L/D\). Start with
remainders \(L,a\bmod L\), tracking coefficients of \(a\) as
\(0,1\). Stop when the smaller remainder is at most \(L/D\).
The larger remainder exceeds \(L/D\) and its product with the
absolute coefficient of the smaller is at most \(L\), by the
determinant identity for successive remainders. This supplies \(d\),
including when the smaller remainder is zero.

Set \(C=dA-en\) and center \(dB\) by
\[
  E=dB-n\left\lfloor dB/n+1/2\right\rfloor,\qquad |E|<n/2 .
\]
The strict inequality uses odd \(n\). Since \(L\ge512J^2\),
\[
 |C|/n\le 1/D+D/L\le3/(32J).
\]
Also \(128J^3<n\), so \(dJ^2<n/8\). For \(|j|<J\),
\(|dj^2+Cj|<(1/8+3/32)n<n/2\). The original congruence implies
\(dj^2+Cj+E\) is a multiple of \(n\). Its absolute value is
strictly below \(n\). Thus every solution satisfies the single
ordinary quadratic
\[
                         dj^2+Cj+E=0 .
\]

* If \(|C|>2dJ^2\), the only possible integer is the nearest integer
  to \(-E/C\), because \(|j+E/C|=dj^2/|C|<1/2\).
* Otherwise reject if \(|E|>|C|J+dJ^2\). The remaining discriminant
  has fewer than \(6b+13\) bits in absolute value. Test for a
  nonnegative exact square and divisibility of each numerator by
  \(2d\). At \(C=0\) this amounts to checking whether \(-E/d\) is
  a nonnegative integer square, including zero.

Check both the original congruence and root range on every candidate.
This matters if \(d\) shares a factor with \(n\). The replay uses
\(n=100005,\ d=5,\ A=n/5,\ B=-2A-4\). The centered equation admits
\(-2,2\), while the original congruence admits only 2 of those.

### Why a true root rarely gives two strip points

If two points pass, their positive difference \(v<2J\) satisfies
\(\|vA/n\|\le(4J+4)/L\), where the norm denotes distance to an
integer. Substitute \(x=\pm r-jW\) for the true root to get
\[
              \|2Kvr/n\|\le\eta=(4J+4)/L+4J^2/n .
\]
For uniform \(S\bmod n\) on a prime \(n\equiv3\bmod4\), each odd
root occurs on exactly two inputs \(S=\pm r^2\bmod n\). The event is
invariant under \(r\mapsto n-r\), and \(2Kv\) is a unit. Its probability
for fixed \(v\) is at most \(2\eta\), counting nonzero inputs. The
union bound costs \(4J\eta\). Reduction of the actual shared word
adds less than \(2^{-512}\) in total variation. These bounds give
the table above.

## Alternative without a binary lift

For \(s=0\), write \(u=P+fH\) and search only the short interval
\[
                  0\le X_f=Y+nP+nHf<n^2 .
\]
There are at most \(\lceil n/H\rceil=k\) consecutive integers \(f\).
At each odd prime \(\ell<2^{30}\), filter by whether \(X_f\) is a
square, including zero. The coefficient \(nH\) is invertible modulo
\(\ell\) after the sieve. Thus the pattern is a cyclic shift of the
quadratic residues or the nonresidues, with zero always allowed.
One can store both periodic bit patterns once per prime and intersect
64 positions at a time. The replay builds the shifted patterns
directly for its short intervals. Check surviving integers with an
integer square root and exact equality.

For a correct prime prediction, any false neighbor at offset \(j\)
requires \(r^2+nHj\) to be square at every filter prime. Use the
first 180 primes from 32,771 through 34,549. At most two divide any
nonzero \(|j|<2^{31}\). For every other prime the local fraction of
roots passing is at most \((1+1/\ell)/2\). Indeed for \(a\ne0\),
\(y^2-r^2=a\) has \(\ell-1\) solutions by factoring, with at most
two zero ordinates. The product of all filter primes is below
\(2^{2880}\). The event is invariant under integer negation. On the
uniform odd representatives in \([1,n)\), reduction modulo this odd
product differs from uniform by at most \(2^{2881}/(n-1)\), since
the step two permutes the product ring. Hence the chance of any
extra survivor on a correct prediction is below
\[
 2^{32}\left[(32769/65536)^{178}+2^{2881}/(n-1)\right]+2^{-512}
 <2^{-145}.
\]
The event can therefore be charged as a loss if using a cap of one
integer square-root call.

The lift avoids scanning \(2^{25}\) possible 64-position blocks.
The mask approach avoids the lift but can require up to 180 mask
intersections per block, plus forming the local residues. For the
lift, most of the full-width cost is in Hensel updates and the exact
square when the strip survives. The short recovery uses bounded
scalar products and at most a small quadratic discriminant after
that square. The target-size time for either route is unmeasured.

## Why one quotient cannot be shared across the list

Allow a common \(P\) chosen after seeing \(S\), even with a fixed
position-dependent offset \(a_i\) in the prediction \(P_i=P+a_i\bmod H\).
Fix two different positions and two signs. Any matching odd roots
must satisfy
\[
 r_i^2-r_j^2\equiv(\sigma_i-\sigma_j)S-a_i+a_j\bmod H .
\]
Each root pair specifies one \(S\bmod n_i n_j\) by
CRT, using pairwise coprimality from the sieve.

With equal signs, for each \(r_i\) at most four odd residue classes
of \(r_j\bmod H\) qualify. Thus there are at most
\((n_i/2)4\lceil n_j/H\rceil\) root pairs. Each specified CRT class
has probability at most \((1+2^{-160})/(n_i n_j)\). Since
\(H\mid n_j+1\), this contributes less than \(4/H\) per sign choice.
With opposite signs, the relation also fixes \(S\bmod H/2\) when
soluble. The product \(n_i n_j H/2\) exceeds the entire input range.
Each pair of roots therefore selects at most one word. The probability
per sign choice is less than \(n_i n_j/2^{2m+222}<2^{-160}\).

There are fewer than \(2^{47}\) position pairs. Counting both choices
of each sign pattern gives at most
\(2^{47}(8/H+2\cdot2^{-160})<2^{-111}\) probability of any collision.
This applies even to composite moduli. A prediction rule whose offsets
depend on \(S\) requires separate analysis.

## Checks

The replay exhausts 4,092 odd lifts and constructs 240 signed cases
with \(m=640,752,1024,2048\). Of these, 96 had empty strips, 72 had
a unique point and 72 triggered exact centering. The independent
integer-square scan agreed on 80 cases. Two small coprime positions
also checked the common-quotient congruence by enumerating all words
consistent with each pair of odd roots.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B root_quotient.py
