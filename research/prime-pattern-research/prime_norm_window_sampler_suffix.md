# Streaming the XOR of zero positions

The [15-bit selector](prime_norm_window_sampler_walk.md) can use
one final answer per block. A general-purpose streaming implementation
for arbitrary additive updates modulo 3,600 needs **387,103 bits**
of state on 32,767 slots. Restricting the input to repeated positive
hits with a mark at each untouched slot gives an exact 32,767-bit
bitmap. Both fit in a small memory allocation. These bounds concern
summarizing an available stream. Generating that stream is a separate cost.

## Scope

Write \(w=32767\), label the slots by distinct nonzero 15-bit words
\(1,\ldots,w\), and request
\[
                   F(x)=\bigoplus_{i:x_i=0} i.
\]
The empty XOR is zero. A modular stream adds arbitrary deltas to
individual counters initially zero in \(\mathbb Z/q\). Assume every
prefix vector and every common continuation below is legal. The
positive-hit variant sets a bit on receipt of a slot ID and allows
duplicates. A promise on the number of zeros concerns the final vector.
The actual arithmetic distribution can constrain inputs, their order,
and their correlations. Applying a worst-case bound there requires
showing the requisite inputs and continuations occur.

## Exact streaming state

For \(q\ge3\), any two different prefixes \(x,y\) of the same
length can be distinguished. At a differing coordinate \(i\) add
\(-x_i\). At each other coordinate add a value avoiding both
\(-x_j\) and \(-y_j\). The two answers are \(i\) and 0. This works
even under a promise of at most one zero. One update per coordinate
suffices for each prefix and each continuation. Two prefixes sharing
a state would force identical answers. Storing the entire vector
attains the lower bound of \(q^w\) states. The state count refers
to persistent information between updates.

Under the stronger promise of **exactly one** zero, take all prefixes
whose coordinate sum is zero modulo \(q\). They number \(q^{w-1}\)
and distinct ones differ in at least two places \(i,j\). Add \(-x_i\)
and \(-y_j\) there, avoiding zeros elsewhere. Both final vectors have
a unique zero at different positions. Conversely, retaining the first
\(w-1\) counters suffices because an absent zero there fixes the last
slot. The minimum is \(q^{w-1}\) states. For a nonadaptive sketch
of scalar linear forms modulo \(q\) followed by arbitrary decoding,
these arguments require respectively \(w\) or \(w-1\) responses.
A prefix sketch can be updated with the sketch of a common suffix.

The restriction \(q\ge3\) matters. At modulus two each odd update
toggles membership in the zero set and one can XOR the label into
a running answer. Even for a larger modulus, a guarantee that every
update belongs to a fixed subgroup can reduce the effective alphabet.
For example, multiples of 30 in modulus 3,600 give alphabet 120.
A constraint on final values alone need not constrain earlier updates.

For repeated positive hits, two different bitmaps differ at some
slot \(i\). Hit every other slot, yielding answers \(i\) and 0 in
some order. Prefixes can be padded to equal length with repeated
hits when nonempty. If a clock is free and the empty bitmap occurs
only at time zero, there are still \(2^w-1\) possible nonempty
bitmaps at a fixed positive time, requiring \(w\) bits. The bitmap
attains this. The exactly-one promise gives at least
\(\binom{w}{\lfloor w/2\rfloor}\) states by taking equal-weight
bitmaps and leaving unhit one slot unique to each of two prefixes.
A bitmap omitting the last position gives an upper bound of \(w-1\)
bits. If every incoming ID is guaranteed distinct, XORing the hits
against the initial answer already suffices.

## Worst-case error

Consider a streaming algorithm with \(s\) bits and error at most
\(\delta<1/2\) on each legal input with at most one zero. Let
\(X\) have independent coordinates uniform on \(1,\ldots,q-1\).
Expose the public randomness, independent of \(X\), and the
state after the prefix. For each \(i\), simulate the continuations
adding \(-a\) at slot \(i\) for all \(a=1,\ldots,q-1\). Put \(a\)
on a list when the answer equals \(i\). The true value is missing
with probability \(\epsilon\le\delta\). The expected count of
false entries is at most \(A=(q-2)\delta\).

Conditional on a hit, the expected list size is at most
\(1+A/(1-\epsilon)\). By splitting on a miss and using Jensen's
inequality on hits, the conditional entropy of \(X_i\) given the
state and coins is at most
\[
 h_2(\epsilon)+\epsilon\log_2(q-1)
 +(1-\epsilon)\log_2(1+A/(1-\epsilon))
 \le h_2(\delta)+\delta\log_2(q-1)+\log_2(1+A).
\]
The final term uses monotonicity of \(t\log(1+A/t)\) for \(t>0\).
Independence of coordinates before observing the state, followed
by subadditivity of conditional entropy, yields
\[
 s\ge w\big[(1-\delta)\log_2(q-1)-h_2(\delta)-\log_2(1+A)\big].
\]
For positive hits take a uniform prefix bitmap on the first \(w-1\)
slots, always hitting the final slot to allow fixed-length padding.
Hitting every slot except \(i\) recovers any one prefix bit, giving
\(s\ge(w-1)(1-h_2(\delta))\). With a permitted no-op, use all
\(w\) bits. Equivalently take the uniform distribution over all
nonempty bitmaps at a fixed length. The latter gives
\(s\ge\log_2(2^w-1)-w h_2(\delta)\) without no-ops.

Here \(\delta=.0009/320\) is one illustrative error allocation
using a union bound over 320 blocks. A guarantee averaged over
the actual block distribution can behave differently.

| Update alphabet | Exact bits | Exact packed bytes | Randomized lower bits | Randomized lower bytes |
|---|---:|---:|---:|---:|
| Positive bitmap | 32,767 | 4,096 | 32,766 | 4,096 |
| 60 | 193,552 | 24,194 | 192,747 | 24,094 |
| 120 | 226,319 | 28,290 | 225,905 | 28,239 |
| 3,600 | 387,103 | 48,388 | 386,611 | 48,327 |
| 7,200 | 419,870 | 52,484 | 418,913 | 52,365 |

## Adaptive scalar linear queries

Let \(3\mid q\). Each query reads a linear form modulo \(q\) on
the final raw counters, chosen from previous replies. Restrict
the counters to multiples of \(q/3\). Queries then read a single
trit on \(\mathbb F_3^w\). On any fixed transcript of \(d\)
queries the surviving vectors form an affine space \(x+V\)
with dimension \(r\ge w-d\). Take a transcript containing
an all-nonzero vector \(x\).

For exact unrestricted XOR, write \(L_i(v)=-v_i/x_i\) on \(V\).
A mark requires \(L_i(v)=1\). For any nonzero form \(L\) on \(V\),
XOR the leaf outputs on both fibers \(L=1\) and \(L=0\). The
result is zero since the leaf is constant and the fibers have
equal size. Forms independent of \(L\) occur equally often on
the two fibers. The zero form and the other nonzero multiple
of \(L\) contribute nothing. Each occurrence of \(L\) contributes
its label an odd number of times. Thus the labels of each group
of identical nonzero forms must XOR to zero. Each group needs
at least three labels. Coordinate restrictions span \(V^*\),
so \(3r\le w\) and \(d\ge21845\).

This dimension bound on one constant leaf is attained. Start
with groups \((1,2,3)\), \((4,5,6,7)\). To extend from \(h\)
bits to \(h+2\), retain the old groups and add a triple
\((01\,x,10\,Tx,11\,(I+T)x)\) for each \(h\)-bit string \(x\).
Choose \(T,I+T\) invertible, using one three-bit block and
two-bit blocks as in the replay. Every label appears once.
Every group XORs to zero. One independent trit per group,
repeated at its coordinates, gives a constant leaf containing
the all-ones vector and of dimension 10,922. This construction
concerns one leaf, leaving the optimal worst-case tree depth open.

For the weaker objective of correctness only with **at most one**
zero, use two sets \(A,B\) of positions and trits
\(x_i=2-[i\in A]-[i\in B]\). A zero means membership in both
sets. Each query can be simulated by exchanging two trits, one
partial sum from each set. A transcript therefore describes
a rectangle of pairs of sets, with at most \(9^d\) transcripts.
Each zero-answer rectangle contains no pair intersecting in
exactly one element.

Such a rectangle contains at most \(2^w\) disjoint pairs.
For the induction, split both families by absence or presence of
the last element and delete that element to obtain
\(A_0,A_1,B_0,B_1\), now denoting families. Write \(m_{ij}\)
for the disjoint counts in \(A_i\times B_j\). The desired count
is \(m_{00}+m_{10}+m_{01}\). Both
\((A_0\cup A_1)\times B_0\) and
\(A_0\times(B_0\cup B_1)\) avoid singleton intersections.
Their disjoint counts together cover the desired sum, since the
two overlap corrections inside \(A_0\times B_0\) are disjoint.
Indeed, a pair in both corrections would be disjoint in
\(A_1\times B_1\), giving a singleton intersection in the
original rectangle. Apply induction to those two smaller
rectangles starting with one pair at width zero.
All \(3^w\) disjoint pairs must receive a zero answer, so
\(9^d2^w\ge3^w\), giving \(d\ge6047\).

These query bounds apply to scalar linear forms on **raw counters**.
The [26 shuffled queries](prime_norm_window_sampler_residue.md)
operate on marks after the zero test. Grouped nonlinear functionals
can use different information.

## Checks

The [replay](prime_norm_window_sampler_suffix.py) checked 13,006
modular prefix pairs, 771 equal-sum singleton pairs, 8,128 bitmap
pairs and 595 antichain pairs. All 11,873 small affine profiles
passed the fiber identity. The constructed partition covered
all 32,767 labels. Enumeration on three coordinates examined
65,536 rectangles, of which 1,400 avoided singleton intersections.
The largest allowed count of disjoint pairs was eight.
Three low-priority offline M4 runs took .52 CPU seconds and
.60 summed wall seconds, with 30,228,480 bytes peak RSS.
A separate scalar check used .02 CPU and .05 wall seconds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_suffix.py
~~~
