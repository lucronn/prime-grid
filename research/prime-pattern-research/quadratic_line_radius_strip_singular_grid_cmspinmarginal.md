# One-sided observations and parity after summing both ends

## Protocol · 2026-12-19

For the [signed tree](quadratic_line_radius_strip_singular_grid_cmfivebranch.md)
write \(z=5^Y,\ Q=2^m,\ r=K-s\), with \(s\) fixed final
signs. At \(K=166490646,\ 1\le s\le128,\ 2\le m\le55491882\),
condition on \(Y=y\bmod Q\), primitive content and absence
of trial divisors through any cutoff up to TF45. Predict
that the first \(r-m-12000\) free signs still have total
variation distance less than \(2^{-78}\) from uniform,
and likewise the last \(r-m-12000\) free signs. This covers
any one-sided predictor on the revealed signs. A joint
observation of both ends needs a separate estimate.

* Split the free signs into a left piece, \(m-1\) middle
  signs and a right piece. Extend the [exact collision count](quadratic_line_radius_strip_singular_grid_cmfivecut.md)
  to vectors obtained by a local unitary product at one end.
  Charge the shared boundary signs in the inner products.
  Compare the left and reversed right cases. Use the
  [common-sign walk](quadratic_line_radius_strip_singular_grid_cmspinwalk.md)
  on the short hidden end of length \(m+12000\), and bound
  the other end with an arbitrary event depending on all
  its signs and the middle. Include the actual error of
  the [two sieve sums](quadratic_line_radius_strip_singular_grid_cmspinrough.md).
* In a second split, sum over both ends of length \(m-2\)
  modulo two, retaining the remaining middle and one
  matching key. Predict that at least .49 of all primitive
  screened words at the prescribed target occupy singleton
  cells even before filtering. Price the explicit output
  size and rank for a fixed target. Test how much survives
  summing only \(m-32\) signs at each end. Distinguish the
  full intermediate table from its scalar sum.

Use \(m=2,3,4\), then 5 and 6, testing exact vector moments
on lengths one through seven for both sides, with arbitrary
fixed exterior signs, the seven-shell action, noncommuting
signed permutations and scalar signs. Compare the weighted
bound with a mask depending on the end and middle together.
Reverse the order of multiplication as a negative control.
Check the key collisions on raw signs, primitive content and
trial screens at seven and 23 by independent integer folds
and tree steps. Test singleton transfer and the resulting
identity submatrices on every target on short trees, first
up to nine free signs and then through thirteen. Compare
the actual one-sided variation with the loss in the union
bound. Use a middle shortened by one as a control. Check
the physical margins with integer inequalities only. Reject
any identity on one discrepancy. The finite counts test
the algebra, with no premise of mixing on short trees.

### Extension after the first pass

The pass found the two-end identity on all the short slices
and caught an overstatement in the size comparison. The raw
fraction .054 times a retained fraction near one half exceeds
\(1/64\), below \(1/32\). Use the smaller lower bound.
Try hiding any single interior block, while giving the
observer all other signs on **both** sides. First allow
\(m+12000\) hidden signs when one adjacent free interval
has room for \(2m-1\) observed signs. Then try \(m+20000\)
hidden signs through \(m=41617630\) with no placement
restriction. Use two buffers of \(m-1\) signs and pay
the full matrix dimension in the mean-square estimate.

Check the exterior convolution law on empty, asymmetric
and balanced ends for widths two through five. Test the
stronger prediction of collision mass for every difference
of keys, including separate zero and even nonzero differences.
Check the effect of reusing one buffer in both places as a
negative control. Verify the full-key decomposition with
a freely varying inner word. Include the worst shell sizes
and prime moduli in the physical cost.

## The marginal theorem

Take \(K=166490646,\ r=K-s,\ 1\le s\le128\) with a fixed
suffix of \(s\) signs. Use uniform free signs and condition on
\[
 \mathcal D=\{Y=y\bmod Q,\ c=1,\ N\text{ has no prime divisor
 through }Z\},
 \quad 2\le Z\le 2^{45},\qquad Q=2^m,
\]
where \(c\) is the [primitive content](quadratic_line_radius_strip_singular_grid_cmspinmass.md)
and \(N=2^{2K+3}-z^2\). For every \(y\), the distribution of
the **observed signs** differs from the uniform distribution
in total variation by less than \(2^{-78}\) in these cases.

* \(2\le m\le55491882\). Hide a contiguous interval of
  \(m+12000\) free signs and observe all the other free signs.
  Require that at least one of the observed intervals has
  length at least \(2m-1\). In particular either the first
  or the last \(r-m-12000\) signs can be observed.
* \(2\le m\le41617630\). Hide a contiguous interval of
  \(m+20000\) free signs anywhere and observe the rest.

The interval is fixed before the draw. Subsets and arbitrary
functions of the observed signs inherit the same bound.
The sampling unit is a word, so a label with several
representations can contribute several times.

## A vector collision identity

Fix all exterior signs and use an end \(P\) of length
\(l\ge1\) with \(m-1\) adjacent buffer signs \(M\) on its
inner side. Keep the final sign of the entire word fixed.
Set \(X(P,M)=Y\bmod Q\) with the other signs at reference
values. An additive offset depending on \(M\) is harmless.
Let \(U(P)\) be any product of unitary matrices along the end,
applied from the outside toward the buffer. In particular,
the nearest signs act last. Use \(\sigma(P)\) for the
product of the signs and put
\[
 A_{M,x}=Q2^{-l}\sum_{P:X(P,M)=x} U(P)v .
\]
For uniform independent \(M,x\),
\[
 \boxed{\displaystyle
 \mathbb E\|A_{M,x}\|^2=(Q-2)2^{-l}\|v\|^2
       +\|\mathbb E_P U(P)v\|^2
       +\|\mathbb E_P \sigma(P) U(P)v\|^2 .}                  \tag{1}
\]

Expand the squared norm into ordered pairs. The diagonal
contributes \(Q2^{-l}\|v\|^2\). For distinct ends strip
their \(t\) shared signs next to the buffer. The common
unitary cancels in the inner product. For fixed remaining
heads the [signed minor](quadratic_line_radius_strip_singular_grid_cmfivecut.md)
shows that varying **both** those \(t\) signs and the
\(m-1\) buffer signs takes the log difference through one
parity class exactly once modulo \(2^{m+t}\). Two strings
first differing after \(j\) signs measured from the heads
give differences separated at order \(1+j\). Every free
sign toggles log parity, including when studying the right
end in reverse order, since the final sign is fixed.
The average collision weight after multiplying by \(Q\)
is therefore \(1+\sigma(P)\sigma(P')\). These two terms
summed over all pairs give the two squared means in (1).
Replacing their diagonal weight two by \(Q\) finishes it.
For fixed pairs, varying only \(M\) need not give that law.

With \(v=1,\ U=1\), the mean is one and the variance is
\((Q-2)2^{-l}\). Inserting any scalar weights
\(|f(P,M)|\le1\) in the vector sums gives the inequality
\[
           \mathbb E\|A^f_{M,x}\|^2
                \le(1+(Q-2)2^{-l})\|v\|^2                    \tag{2}
\]
by taking absolute values before the scalar count.
The same pair argument also yields the exact difference
law for independent uniform \(P,P'\) sharing \(M\):
\[
 \Pr(X(P,M)-X(P',M)=d)=
 \frac1Q+2^{-l}\left([d=0]-\frac{1+(-1)^d}{Q}\right).         \tag{3}
\]
Thus every Fourier coefficient of this difference law
at a character of order at least four is \(2^{-l}\).

## Observations with a long free interval on one side

First put the hidden interval \(R\) to the right of a
buffer \(M\) and an observed piece \(P\) of length \(l\ge m\).
Freeze any observed signs after \(R\) temporarily. Write
\(j=|R|=m+12000\). The minor gives
\[
                   Y=X(P,M)+V(M,R)\bmod Q
\]
by using a fixed opposite end as reference in each term
and subtracting one reference value. At every \(M\),
\(x\mapsto y-x\) permutes the right keys. For an arbitrary
event \(f\) on the observed signs, multiply the two normalized
scalar counts at those keys, inserting \(f\) on the left.
Averaging the product over \(M,x\) gives \(Q\mathbb E[1_{Y=y}f]\).
Replacing the right count by one gives exactly \(\mathbb E f\).
By (1), (2) and Cauchy–Schwarz the difference is at most
\(\sqrt2\,2^{-6000}\).

Now impose an event \(E\) of size \(D\) on a product of the
[antipodal shells](quadratic_line_radius_strip_singular_grid_cmspinwalk.md),
with uniform mass \(\nu\). On the mean-zero space start
with a centered point vector of norm at most one and end
with a centered indicator vector of norm at most \(\sqrt D\).
Fixed signs act by permutations. The normalized vector
counts based on these two vectors enter an inner product
at matching keys, with the buffer permutation between them.
The right end acts by adjoints, in reverse order. For its
unweighted transform, (1) and both walk bounds give second
moment per squared unit norm at most
\[
     (Q-2)2^{-j}+2(j+1)^2 2^{-j}<2^{-11942}.
\]
For the other end use (2) with factor at most two.
The constant component is \(\nu\) times the scalar count.
Combining both estimates gives, for \(D\ge1\),
\[
 \big|Q\mathbb E[1_{Y=y} f1_E]-\nu\mathbb E f\big|
                         < 2^{-5970}\sqrt D .                \tag{4}
\]
For the opposite orientation interchange the endpoint
lengths and use the ordinary walk on the hidden left end.
Average over any frozen exterior before applying the divisor
tail. On a terminal interval \(l=r-2m-11999\ge m+2873\).
When the hidden length increases by 8,000, the same proof
works whenever one observed side has at least \(2m-1\) signs.

## Moving the hidden interval through the middle

Use \(j=m+20000\) now. If both observed sides have at least
\(m-1\) signs, split as
\[
                       P\,M_1\,R\,M_2\,T
\]
with separate buffers of length \(m-1\). Put
\(l=|P|+|T|=r-j-2(m-1)\ge m\). With both buffers fixed,
the log is a sum of three terms, one for each of \(P,R,T\),
by the two zero mixed differences. The exterior increments
relative to fixed ends depend only on their own buffer.
The two exterior key differences thus convolve under
averaging over independent buffers. By (3), the result is
exactly (3) with the total length \(l\). An empty end gives
a point mass at zero, which preserves this conclusion.

The vector weight on the exterior is now a rank-one matrix
formed from the forward point and backward indicator vectors.
Put the two buffer permutations on these vectors. Even if
\(f\) depends jointly on the entire exterior and both buffers,
the scalar collision bound gives mean squared Hilbert–Schmidt
norm at most \(2D\) for its normalized key sums. On the
hidden interval the centered matrix is the action on the
mean-zero subspace. Fix \(M_1\), apply (1) to each orthonormal
input on this subspace using \(M_2\), then average over \(M_1\).
The sum of the second moments is at most
\[
       n\big((Q-2)2^{-j}+2(j+1)^2 2^{-j}\big)
                            <n\,2^{-19942},
\]
where \(n\) is the number of shell points. The scalar
calculation uses the single vector one as before. The
Hilbert–Schmidt pairing therefore replaces the right side
of (4) by \(2^{-9970}\sqrt{Dn}\). If an observed side has
fewer than \(m-1\) signs, the opposite side has at least
\(2m-1\) by \(r\ge4m+19998\). Use (4) directly in that case.

### Applying the sieve

Divide by \(Q\Pr(Y=y)\), within \(2^{-7436}\) of one,
and use the [joint sieve](quadratic_line_radius_strip_singular_grid_cmspinrough.md).
For each content divisor \(q\le2^{288}\) use both orders
79 and 80 of inclusion-exclusion on the remaining trial
primes. The event \(f\) is an indicator, so the pointwise
inequalities still hold. At a trial product \(d\le2^{3600}\),
\(D\le2^{80}d\) and \(n\le(qd)^2\) by the antipodal
quotient sizes. There are at most \(2^{3888}\) terms per
order bound. Including a spare factor four, the summed
errors for (4) and the interior estimate are bounded by
\[
  2^{3888+1840+2-5970}=2^{-240},\qquad
  2^{3888+1840+3888+2-9970}=2^{-352}.
\]
For the interior case using just one buffer the first
bound suffices. The uniform model has common multiplier
\(\mathbb E f\) for every intersection. Its Bonferroni
gap is below \(8\cdot2^{-140}\) and its content tail below
\(2^{-141}\). On the actual words the absolute divisor tail
is below \(2^{-86}+2^{-4814}+2^{-1000000}\), since imposing
\(f\) only reduces the nonnegative divisor count. Hence
\[
 \big|\Pr(f,c=1,A_Z\mid Y=y)-\Pr(f)\,C W(Z)\big|<2^{-85}
\]
with \(A_Z\) the trial screen. Taking \(f=1\) gives the
same error and survival above .054. The desired uniform
bound follows from \(2\cdot2^{-85}/.054<2^{-78}\).
This controls every event on the stated observed signs.
An adaptive choice of the unobserved interval that uses
its contents is outside this argument.

## How much survives two actual parity sums?

Use a different split \(P\,M\,T\) with both end lengths
\(a=m-c_0\ge1\) and \(c_0=2\) or 32. Retain all of \(M\)
and the left key \(x\). At each \((M,x)\) sum modulo two
over **both** ends with matching keys \(x,y-x\), applying
the primitive and trial conditions to each pair before
summing. Here \(|M|=r-2a\ge m-1\), so the sum of the two
keys is exact. Two matching left ends for the same key
would agree in output modulo \(Q\) for every continuation
after the first \(m-1\) signs of the middle. Their key
difference is independent of the rest by the minor.
Consequently the event that \(P\) has any competitor uses
only the first \(a+m-1\) signs. The analogous right event
uses only the last \(a+m-1\). Both lengths fit the first
part of the marginal theorem.

Under uniform signs the expected number of other ends at
the same key is \((2^a-2)/Q\) by (3) at zero after removing
the actual end. Thus the fraction of words in \(\mathcal D\)
with **no competitor on either side** is at least
\[
                1-2(2^a-2)/Q-2\cdot2^{-78}.                 \tag{5}
\]
For \(c_0=2\) this exceeds .49. For \(c_0=32\) it exceeds
.9999999995. Each such word gives a different cell, with
exactly one pair even before filtering, so its parity is one.
The same singleton remains a unit if the surviving pair is
weighted by a monomial recording the rest of its address.

There are more than \(.054(1-2^{-7436})2^{r-m}\) words in
\(\mathcal D\). Thus for \(c_0=2\) the table contains more
than \(2^{r-m-6}\) nonzero cells, among \(2^{r-m+4}\) cells.
In fact the singleton fraction of the table exceeds
\(.49\cdot.054(1-2^{-7436})/16>2^{-10}+2^{-11}\).
More than a \(2^{-10}\) fraction of middles therefore have
at least \(2^{m-11}\) singleton keys. At each such middle,
choose one pair per singleton key. They use distinct rows
and columns, and every cross between two different keys
misses \(y\). They give an identity minor of that size in
the matrix of screened primitive indicators at this fixed
target. This is valid over the binary field and after
arbitrary row or column permutations.

At \(m=55491882,\ s=128\), the nonzero cell count exceeds
**\(2^{110998630}\)** even after summing over 55,491,880
signs at each end. This rules out enumerating all surviving
cells at that intermediate precision at the
[24-answer price](quadratic_line_radius_strip_singular_grid_cmspinbudget.md).
The proof leaves open a direct computation of their scalar
sum or a single prescribed higher coefficient. In particular
it gives no density estimate at the full 166,490,621-digit
lag-22 address.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinmarginal.py
~~~

The [checks](quadratic_line_radius_strip_singular_grid_cmspinmarginal.py)
matched 70 scalar and 280 vector moments including the
masked inequalities. Reversing the order broke 55 vector
comparisons. All 62 complete gaps gave separability and
all 31 shortened ones failed. With two buffers there were
3,400 center comparisons and 300 exact difference counts.
Reusing the same buffer changed 148 counts.

Of 16,032 direct folds, conditioning across three overlapping
cutoffs gave 30,995 incidences in 593 occupied slices.
There were 20,517 pairs isolated on both ends and 23,341
odd cells, with 7,654 incidences lost to parity. For each
slice the replay charged the two **measured** marginal
variations in (5) in place of the large-height bounds. The
isolated pairs had distinct rows and columns per middle,
as required by the tested key identity. An independent
paper audit checked the vector argument, one-buffer theorem
and numerical margins. The two runs, including the initial
size comparison, used **.70 M4 CPU seconds**, .73 summed
wall and 27,770,880 bytes peak RSS. No target-sized powers,
sieves, trained model, GPU or cloud.
