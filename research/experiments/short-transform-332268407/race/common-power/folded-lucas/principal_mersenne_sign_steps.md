# Sparse changes of orientation for the odd-power bit

The [odd-power test](principal_mersenne_power_sign.md) permits a different
orientation L of the opposite pairs for each probe. Choosing a moving
window of d independent priorities reduces the expected number of sign
changes by a factor \((d+1)/2\). A matching local lower bound and a
separate bound for shared orientations limit this approach.

For a hypothetical prime \(M=2^p-1\) at the digit threshold, a grid of
three random nonsquare V values and 43 random nonsquare U values has the
following property with probability exceeding \(1-2^{-64}\). **Every
single orientation shared across the grid leaves more than
\(2^{213552450}\) nonzero terms**, even after the paired XOR at each
input. The bound counts support in this representation. Separate
orientations per probe, cancellation across inputs and direct computation
of an aggregate by other methods fall outside it. This grid is a test of
sharing. Its probes are dependent and the failure probabilities for an
independent primality screen do not apply. [Exact replay](principal_mersenne_sign_steps.py)

## One cycle and local changes

Let \(H=(\mathbf F_M^\times)^p\), \(G=H^2\) and
\(n=|G|=(M-1)/(2p)\). Here p is an odd prime at least 5, the order of
two is p, and n is odd. Thus \(H=G\cup(-G)\). Each nonzero orbit of x
under signed powers of two gives a different \(y=x^{2p}\in G\).
Take \(W=V^p\) and
\(P_W(y)=L(y)(1-L(Wy))\). Write \(k_W=\sum_{y\in H}P_W(y)\).
It counts the opposite pairs which flip, since \(L(-y)=1-L(y)\).

For nonsquare V write \(W=-v\) with \(v\in G\). If v has order h,
each cycle of opposite pairs has odd length h and \(W^h=-1\). Each
cycle requires at least one flip, so \(k_W\ge n/h\). This is exact.
Assign independent distinct priorities and independent fair signs to
each opposite pair, using complementary signs at opposite members.
Define L at y by taking the signed label of the least-priority pair in
\[
                         y,Wy,\ldots,W^{d-1}y.
\]
For \(d=h\) only the step that removes and reintroduces the winning pair
at its negative causes a flip. For \(d<h\) the window and its shift have
\(d+1\) different pairs in their union. The winning pair changes with
probability \(2/(d+1)\), and the new sign then differs with probability
one half. Hence \(\mathbb E k_W=n/(d+1)\).

More generally any balanced orientation rule based on the random pair
labels within d consecutive positions has expected flip probability at
least \(1/(2d)\) when \(2d\le h\). Indeed the two windows d steps apart
are independent, so their signs differ with probability one half.
At least one of the intervening d steps must then change sign. Average
over uniform y. This limits expected sparsification relative to local
window length. A sliding implementation could reuse labels between
adjacent windows, but traversing that cycle still takes h positions.

## Simultaneous windows

For m multipliers use the minimum priority among
\(y\prod_i W_i^{j_i}\) for \(0\le j_i<d\).
If distinct index vectors in \(\{0,\ldots,d\}^m\) give different
opposite pairs, each shift changes the sign with probability \(1/(d+1)\).
The two boxes differ on \(2d^{m-1}\) points among \((d+1)d^{m-1}\)
points of the union. This uses \(d^m\) positions per box.

For independent uniform nonsquare V, the projections of the W to the
opposite-pair group are independent uniform elements of the cyclic group
of size n. A nonzero difference vector c in \([-d,d]^m\) gives a collision
with probability \(\gcd(n,c_1,\ldots,c_m)/n\). Expanding the gcd by
\(\sum_{a\mid \gcd}\varphi(a)\) and summing the union bound over c gives
at most
\[
             \frac{(3d)^m}{n}\sum_{a=1}^d a^{1-m}.
\]
Indeed a nonzero coordinate bounds the common divisor by d, and at most
\((3d/a)^m\) vectors are multiples of a. For fixed \(m\ge3\) the sum
is below two, so a sufficiently small constant times \(n^{1/m}\) gives
a feasible d with high probability. This establishes the support scale
\(O_m(n^{1-1/m})\) by averaging over priorities. Computing the orientation
by a literal window at that scale still requires order n labels.

## A lower bound for any shared orientation

Use \(\|\theta\|\) for distance to the nearest integer. For a list of
steps \(w_i\) in a finite cyclic group, suppose that for every character
\(\chi\) under consideration some \(\chi(w_i)=e^{2\pi i\theta}\)
has \(\|\theta\|\ge1/D\). The average of this character on powers
1 through D has magnitude at most \(1/(2D\|\theta\|)\le1/2\) by
geometric summation. Write \(T_w f(y)=f(wy)\) and normalize norms by
group size. Parseval gives
\[
 \sum_i D^{-1}\sum_{j=1}^D\|f-T_{w_i^j}f\|_2^2
 \ \ge\ \sum_{\chi\ \mathrm{considered}}|\widehat f(\chi)|^2.
\]
For a Boolean function, squared distance equals the proportion of
differing values. Telescoping the j steps bounds the left side by
\((D+1)\sum_i\|f-T_{w_i}f\|_2^2/2\).

Use this on H with \(f=L\). The centered orientation \(L-1/2\)
has energy \(1/4\), entirely on the n characters with \(\chi(-1)=-1\).
The proportion of differing values is \(k_{W_i}/n\). Consequently
\[
                      \sum_i k_{W_i}\ge n/(2(D+1)).
\]
For each odd character of order \(2e\), its values on a uniform
nonsquare step are uniform over the e odd powers of a primitive
\(2e\)-th root. At most a fraction \(4/D\) lie within distance \(1/D\)
in turns from 1. The fraction is zero if \(2e\le D\), and otherwise
the count is at most \(2e/D+1\). The probability of any failed character
condition among m independent choices is at most \(n(4/D)^m\).

Set \(D_m=2^{\lceil(p+67)/m\rceil+2}\), giving failure below \(2^{-67}\).
For \(332192807\le p\le500000000\), \(n>2^{p-30}\).
At the lower endpoint this gives total downward step counts larger than
\(2^{166096336}, 2^{221461815}, 2^{329617634}\) for m equal to 2, 3 and
129, respectively. For \(U=-1\) this also counts paired XOR support,
since \(P_W(y)\) and \(P_W(-y)\) cannot both be one.

## Accounting for cancellation inside the pair

Independently choose \(t+1=43\) nonsquare U and set \(U_j^p=-A_j\)
with \(A_j\in G\). Put \(a_j=A_j/A_0\), so \(a_0=1\) and the other
\(a_j\) are independent uniform shifts in G. For each W let
\[
 F(y)=P_W(y),\quad J(y)=P_W(-A_0y),\quad
 X_j=|\{y\in G:F(y)\ne J(a_j y)\}|.
\]
These \(X_j\) count nonzero paired terms. The two supports have sizes
b and c with \(b+c=k_W\le n\) and \(|b-c|\le X_0\).

Use the preceding telescoping bound on G with all nonconstant characters
and \(D=D_{42}\). For a character of order \(d\ge D\), a fraction at
most \(3/D\) of shifts have phase within \(1/D\) of zero. For smaller
d only the kernel meets that interval. Since n is odd, the total
probability of a failed character condition is at most
\[
 n(3/D)^{42}+\sum_{d\ge3} d^{1-42}
 \le n(3/D)^{42}+\frac{43}{40\cdot3^{41}}.
\]
The sum uses at most d characters of each order. Together with the
bound for three W values the failure is below \(2^{-64}\).

For either F or J the support of its change under \(a_j\) is at most
\(X_j+X_0\) by the triangle inequality. Summing the telescoping bounds
for F and J therefore gives
\[
 (D+1)\left(\sum_{j=1}^t X_j+tX_0\right)
 \ge b+c-(b^2+c^2)/n \ge (k_W-X_0)/2.
\]
The last inequality uses \(2(b^2+c^2)=(b+c)^2+(b-c)^2\).
Summing over the three W choices proves
\[
 \sum_{i,j} X_{i,j}\ge
 \frac{n}{2(D_3+1)(2t(D_{42}+1)+1)}
 >2^{p-40-\log_2 D_3-\log_2 D_{42}}.
\]
All bounds hold simultaneously over orientations. At the start of the
current interval \(p\ge335544235\) the last exponent is at least
215,706,939.

## Checks

At \(p=7\) the replay exhausts all 512 orientations on nine pairs,
41,472 paired masks, 84,480 simultaneous-step checks and 1,617,408
paired-shift checks. Single-step minima were \(9,1,1,3,1,1,3,1,1\)
as the shift ranged over the group. Exact priority permutations and
signs gave flip fractions \(1/2\) through \(1/6\) at widths 1 through 5.
All 4,608 full-window controls had one step. At \(p=13\) direct
multiplication checked simultaneous boxes of sizes 16, 8 and 27 with
flip fractions \(1/5,1/3,1/4\). Runtime was 0.19 user CPU seconds.

~~~sh
rtk proxy nice -n 19 python3 -B principal_mersenne_sign_steps.py
~~~
