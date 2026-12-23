# Two cached answers using moments on distinct cube positions

## Result

In the [translated first-arm protocol](prime_cache.md),
the best prediction of the ordinary target parity
from two other first-arm parities is **always even**.
The result holds under Dirichlet GRH. It allows a
decision tree of depth two, observing the first
cache answer before choosing the second lag. Give
the predictor the common arm displacement and
any fixed split of up to **59** anchor bits between
the top and the bottom. Lags are ordinary integers
of magnitude below \(K\) with no wrap. Neither
request may be the target. A repeated request can
be omitted. The other grid displacements are hidden.

The proof uses the old joint sieve only on
**distinct** vertices and a two-form sieve for
the repeated cases. Even a large number of marks
at the same vertices across several lags needs no
high-order repeated-form estimate.

## A pointwise reduction

Take \(k=1,2,3\) translates, including the target
at lag zero. Work first with true prime indicators
on uniform integer shifts. At each of the
\(n=2^{22}\) positions of the first arm let
\(W_i\in\{0,\ldots,k\}\) count primes there across
the \(k\) translates. Write \(e_r\) for the elementary
symmetric polynomial and set
\[
 T_j(W)=\sum_{r=0}^j(-2)^r e_r(W),\qquad
 P_j(v)=\sum_{r=0}^j(-2)^r\binom vr.
\]
Each monomial of \(e_r(W)\) uses \(r\) distinct
vertices. For ordinary binary weights the upper
sign bound at even \(j\) and the lower one at odd
\(j\) follow from the [difference identity](prime_project_arms.md).
For \(W_i>1\) allow the following one-sided error
at \(j=5,6,7\).

Let \(m_*\) be the number of occupied positions,
and put \(d_i=W_i-1\) on just these positions.
Expanding around one gives the identity
\[
 T_j(W)=\sum_{r=0}^{\min(j,m_*)}
       (-2)^r e_r(d)P_{j-r}(m_*-r).
\]
Applying the difference identity to each term
in the appropriate direction bounds \(T_j\) below
at even \(j\), above at odd \(j\), by
\((-1)^{m_*}\sum_{r\le j}2^r e_r(d)\).
With no repeated position the sign inequalities
are exact in direction. With one repeat, the
one-sided error from the true sign
\((-1)^{\sum_i W_i}\) is at most six. With two or
more repeated positions and \(m_*\le9\) it is at
most \(1+\prod(1+2d_i)\le1+5^9\).

For \(m_*\ge10\) there is no error in either
direction. In fact
\((r+1)e_{r+1}(W)\ge(m_*-r)e_r(W)\).
For \(j=6\) pair each negative term with the
following positive term, leaving at least one.
For \(j=5,7\) pair each positive term with its
following negative term. The first pair is at
most minus one and all the others are nonpositive.

## Probability of a repeat

The [wheel parameters](prime_cube_wheel.md) give
\(p=m/(\varphi(m)\log X)<1.08\cdot10^{-7}\),
\(.8995<2np<.9\). Let \(U\) be the length of the
shift interval and \(a\) the anchor. Condition on
the common first-arm shift and the visible anchor
bits. With \(t\) top and \(b\) bottom bits known,
the anchor varies on \(K/2^{t+b}\) consecutive
terms of a progression with step \(2^b\).

For a fixed pair of lags at one vertex, the
[two-form interval sieve](prime_cube_joint.md)
gives a bound \(L=1.5\cdot32.01 p^2\). Indeed the
lag difference has magnitude below \(2K\). The
[singular product estimate](prime_project_flips.md)
still gives less than 1.5 with 166096855 in place
of 166096854. The anchor step is a unit at each
sieving prime outside the original wheel, so all
forbidden-residue counts remain the same. Shortening
the original interval by up to \(2^{59}\) leaves
the sieve remainder below \(2^{-2500}\), absorbed
in the coefficient 32.01.

For two distinct vertices choose a separating
free coordinate. Freeze all other shifts. Given
the anchor, count over this coordinate for the
group on the one side. Then count over the anchor
for the group on the zero side. This bounds the
probability of a specified two-lag repeat at each
by \(L^2\). Thus the probabilities of at least
one and at least two repeated vertices are at most
\[
       3nL<7.1\cdot10^{-6},\qquad
       9\binom n2 L^2<2.6\cdot10^{-11}.
\]
The total one-sided error in the sign bound is
less than \(6\cdot7.1\cdot10^{-6}
+(1+5^9)2.6\cdot10^{-11}<.0001\).

## Distinct-position estimates

Expand each \(e_r(W)\) by assigning one lag to each
of \(r\) positions, in \(k^r\) ways. For an affinely
independent set the [box argument](prime_cube_seven.md)
gives probability \((1\pm2^{-25})p^r\) for each
assignment. Lag translations enter only the constant
vector. With the anchor progression, multiply the
intercept column by \(2^b\). The absolute determinant
is at most \(14\cdot2^b\) with prime factors inside
the wheel, and the inverse row-sum bound is unchanged
or smaller. Use box side \(2^{H/2+200}\) at
\(H=332192808\). The shortest parameter interval
is at least \(2^{H/2+390}\), so the relative volume
error is below \(1401\cdot2^{-190}\). The coordinate
error apart from logarithm variation is at most
\(14\cdot2^{59+29+24-200}<2^{-83}\).
All original and enlarged endpoints remain between
\(X/2\) and \(X\), since \(mK<X/128\) and there
are only 23 shifts plus the anchor and lag.

For the dependent sets use the existing
[split-coordinate sieve](prime_cube_joint.md)
with
\[
 (J_4,J_5,J_6,J_7)=(1100,12500,200000,4000000).
\]
Such a set has a free coordinate splitting it into
two groups of size at least two. Otherwise every
nonconstant coordinate isolates one vertex, giving
independent augmented rows by choosing one such
coordinate for all but at most one vertex.
The anchor group's step \(2^b\) is harmless as above.
Within either group, each difference still involves
another independent shift with coefficient \(\pm1\).
An added lag difference increases the absolute
offset bound from \(24U\) to at most \(26U\), since
\(U\ge K/2\) and only 21 other free shifts remain.
The same \(1.012\) Hölder bound absorbs this change,
and exact coincidences still cost at most \(11/U\).

For dimension 22 the [elementary circuit counts](prime_project_arms_review.md)
give \(C_4<1.65\cdot10^{16}\),
\(C_5<8\cdot10^{19}\), \(C_6<2.3\cdot10^{27}\).
Use the dimension-24 [census](prime_cube_trim.md)
for \(C_7<6.1\cdot10^{33}\). Counting extensions
by \(\sum_{i=4}^r C_i\binom{n-i}{r-i}\), the numbers
of dependent sets have upper bounds
\[
 (D_4,D_5,D_6,D_7)=
 (1.65\cdot10^{16},7\cdot10^{22},
                       1.5\cdot10^{29},2.21\cdot10^{35}).
\]

## Margins

Let \(S_k\) be the expected true sign for \(k\)
translates on the uniform law. Put \(x=2knp\).
The main term of \(E T_j\) is
\(F_j(x)=\sum_{r=0}^j(-x)^r/r!\). Binomial rounding
and independent-tuple errors together cost at most
\[
    e^{2.7}\left(\frac{2.7^2}{2n}+2^{-25}\right)<.000014 .
\]
For an upper bound at even \(j\), charge
\(D_r(2kp)^r J_r\) for even \(r\ge4\) and
\(D_r(2kp)^r\) for odd \(r\ge5\). For a lower
bound at odd \(j\) reverse these roles. This
counts the wrong-sign missing independent terms
and the needed upper sieve terms separately.
Using \(2kp<2k\cdot1.08\cdot10^{-7}\) in these
charges gives the following outward bounds.

| \(k\) | \(j\) | Main term | Dependence cost below | Including .000014 and .0001 |
|---:|---:|---:|---:|---:|
| 1 | 5 | \(>.40591\) | .000001 | \(S_1>.4055\) |
| 2 | 5 | \(>.12793\) | .000014 | \(S_2>.127\) |
| 2 | 6 | \(<.17532\) | .000197 | \(S_2<.176\) |
| 3 | 7 | \(>.01360\) | .0427 | \(S_3>-.030\) |
| 3 | 6 | \(<.22120\) | .0023 | \(S_3<.225\) |

These main-term comparisons follow by substituting
the endpoints of \([.8995k,.9k]\). Odd truncations
decrease since \(F'_j=-F_{j-1}\). On the two intervals
for \(j=6\), \(F_5\) has positive and negative sign,
respectively.

At a fixed two-answer leaf \((i,j)\), write \(M\)
for the probability of an even target and that
leaf minus the probability of an odd target and
that leaf. In the uniform model
\[
       4M=S_1+(-1)^i S_{2,1}+(-1)^j S_{2,2}
                              +(-1)^{i+j}S_3 ,
\]
where the two middle signs use the respective cache
lags. At \(11\) the lower bound is
\((.4055-2\cdot.176-.030)/4=.005875\) for \(M\).
The mixed leaves and \(00\) have larger lower
bounds. A shorter leaf can be refined by unused lags.

Transfer the actual signs before taking this
combination. The restricted anchor set has size
\(K/2^{t+b}\), while the shifted function has support
in an interval of at most \(2K\) starts. Each sign
factors across a free shift, so the [Parseval
comparison](prime_project_arms_hidden.md) costs at most
\[
        22\cdot 2^{-42}\sqrt{2\cdot2^{t+b}}
                                     \le 22/4096 .
\]
The coefficient absolute sum in the margin is one.
The [ordinary extra-mark bound](prime_cube_compact.md)
stays below .000001 per translate. In fact every
cofactor \(f\) is odd, so the square divisibility
condition still selects one anchor residue modulo
\(f^2\). The prime quotient progression has step
\(m2^b\) and the same totient ratio. The endpoint
and large-cofactor errors increase by at most
\(2^{59}\), leaving \(n2^{59-127}\) negligible.
Changing the target or either cache can cost at
most twice the probability of any extra mark.
The distinct-denominator coupling, even at a fixed
first denominator, and sampling slack fit \(2^{-35}\).
Hence the actual ordinary margin at every leaf exceeds
\[
             .005875-22/4096-.000006-2^{-35}>.00049 .
\]

Condition on the visible bits, common displacement
and private coins. Each leaf then specifies fixed
lags, even for an adaptive second request. Predicting
odd on any such leaf strictly increases average error.
The best achievable error equals the marginal
ordinary odd probability, above **.29655** by the
[first-arm estimate](prime_project_flips.md). This
conclusion concerns the first answer. It does not
price an algorithm for obtaining either cached bit.
