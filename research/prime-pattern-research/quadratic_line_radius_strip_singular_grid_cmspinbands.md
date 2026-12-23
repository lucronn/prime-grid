# Uniform completions of a free interval and the error of fixed sign changes

## Protocol · 2026-12-19

Test whether one can condition many more than 3,200 low digits
and still change the next bit with one XOR mask on the whole
free prefix. Unlike an exact permutation, a pairing with a small
exceptional set might be useful on a sampled input. Use the
[signed log](quadratic_line_radius_strip_singular_grid_cmspinprefix.md)
\(Y\bmod2^m\) of the output \(z=5^Y\bmod2^{m+2}\)
with a fixed nonempty suffix. Try to prove an error bounded
away from zero for **every** mask on **every** such slice.
Price both the number of conditioned digits and the fraction
of words witnessing failure. Analyze raw words before content
selection. A content-specific pairing would require a separate test.

First predict that any contiguous free interval of length \(3m-1\)
can realize every low \(m\)-digit target with any exterior signs
fixed. Eight more free signs should give all counts within \(1/16\)
of their mean. Use both endpoint collision counts from the
[minor law](quadratic_line_radius_strip_singular_grid_cmfivecut.md)
with fixed exterior signs, including the case when the terminal
sign lies immediately after the interval. Test \(m=2,3\), then 4
for the first length. Compare direct histograms, the two centered
masses and separability at the cutoff and one digit later.
Test the extra eight signs by the exact second moments. Include
the free final sign as a negative control where possible.

Use three freely completed intervals to compensate four adjacent
test signs. Predict that at \(r\ge16m+28\) free prefix bits,
\(m\ge2\), any nonzero fixed mask has response
\(Y(b\mathbin{\rm xor}d)-Y(b)\bmod8\) different from any chosen
constant on over \(1/32\) of the uniform words in each slice.
Try a stability argument by comparing opposite translations of
two independent residues with the other held fixed. Check the
local four-bit obstruction on all mask patterns and admissible
endpoint parities. Verify compensation and additivity of the
disjoint intervals directly at small \(m\) and both exterior
test positions. Check all window placements on short lengths
and floor arithmetic at the physical height. Use short integer
recurrences only. Reject a claimed identity at its first failure.

### Stronger prediction before the checks

Independent review suggests using the support of a degree-two
residual on the four-bit cube. Predict an error of at least
\(1/6\) with uniform compensated residues. Pairwise independence
of the three compensating residues should then give **over
\(1/8\)** on the original conditioned words. Check the local
support with all odd linear terms modulo four, adjacent
coefficients and all even candidate slopes. Test the density
conversion with integer bounds.

## A local completion theorem

Let \(r\) free signs in the signed tree precede a nonempty
fixed suffix. In any interval of \(2l+m-1\) free signs, \(l\ge m\ge2\),
keep the entire exterior fixed. Let \(N_y\) be the number
of fillings with \(Y=y\bmod 2^m\). Then
\[
  \boxed{\displaystyle
  \left|\frac{N_y}{2^{2l-1}}-1\right|
     \le 2^{m-l}(1-2^{1-m}) .}                                \tag{1}
\]
In particular \(3m-1\) consecutive free signs suffice for
every target. With \(3m+7\) signs the relative error is
strictly below \(1/16\). The assertion is about counting.
It does not give a fast way to select a filling.

Split the interval into ends of length \(l\) and a middle
\(M\) of length \(b=m-1\). By the four-output minor, at
each fixed \(M\) the logarithm is a sum of the two end
functions modulo \(2^m\). In fact the two products across
the minor agree modulo \(2^{b+3}\), and dividing by an odd
unit and taking the logarithm loses exactly two bits. Use
one fixed opposite end to compute each function, assigning
the reference correction to one side.

For either end the sum of squared histogram counts over
all middles and log values is
\[
                    2^{l+b}+2^{2l-1}-2^l .
\]
The [collision proof](quadratic_line_radius_strip_singular_grid_cmfivecut.md)
still applies with arbitrary fixed exterior signs. To see it
directly, for two distinct ends strip their \(j\) shared signs
at the middle boundary. Fix the two remaining heads of length
\(a=l-j\) with opposite signs there. As the \(j+b\) intervening
signs vary, the log difference takes every value of one parity
once modulo \(2^{1+j+b}\). Two fillings agreeing for \(i\)
steps from those heads and differing next give differences
separated at exact order \(1+i\) by the minor. This proves
the assertion in either direction. Every variable sign is
followed by another sign, so each toggles the first log bit.
At \(a=1\) there is no compatible pair. At \(a\ge2\) there
are \(2^{2a-2}\) compatible ordered heads. Each gives \(2^j\)
zero differences at the required precision. Adding these
over \(j\) to the diagonal gives the formula.

Subtracting the mean \(2^{l-m}\) from each cell leaves
squared norm \(V=2^l(2^{m-1}-1)\) on each side. To count
one target permute the second histogram at every middle by
subtraction from the target. The two means contribute
\(2^{2l-1}\). The centered inner product is bounded by \(V\)
by Cauchy–Schwarz, proving (1).

## Uniform failure of fixed sign changes

For \(r\ge16m+28\), any nonzero fixed mask \(d\) on the free
prefix and any target \(y\bmod 2^m\), let
\[
       F(b)=Y(b\mathbin{\rm xor}d)-Y(b)\pmod8 .
\]
On uniform raw words in that slice and for **any** constant
\(k\bmod8\),
\[
            \boxed{\Pr(F\ne k\mid Y=y\bmod2^m)
                         \ \ge\ 750/4097 > 1/6.}              \tag{2}
\]
For \(m\ge3\) preservation of the prescribed digits would
require \(k=0\). At \(m=2\) toggling the next bit while
preserving the first two requires \(k=4\). This is a
statement about fixed masks, including those chosen for
a particular suffix and target.

Take four consecutive test positions meeting \(d\).
On either side put as many intervals of length \(L=3m+7\)
as fit with \(m-1\) buffer signs between variable intervals
and between an interval and the test. The two available lengths
sum to \(r-4\ge4(L+m-1)\). Their separate capacities rounded
down sum to at least three. Choose three such intervals and
fix all remaining signs arbitrarily.

At precision \(m\), the minor again makes \(Y\) additive
between the four sets of variables, with an arbitrary constant
assigned to the test contribution \(X_w\), \(w\in\{0,1\}^4\).
Write \(a,b,c\) for the three interval contributions. The
[signed phase formula](quadratic_line_radius_strip_singular_grid_cmspinprefix.md)
makes \(F\) additive as well. Its distance-two quadratic
terms cancel on subtraction, leaving only adjacent interactions.
Thus \(F\) is a sum of three interval functions and a test
term \(G_w\).

### First choose uniform residues

For each interval and each of its residues choose a representative
word, possible by (1). Let its response contribution be
\(f_1(a),f_2(b),f_3(c)\). Draw \(w,a,b\) independently uniformly,
then set \(c=y-X_w-a-b\). Suppose the mean error in
\[
             f_1(a)+f_2(b)+f_3(c)+G_w=k\pmod8
\]
were below \(2/9\). Write \(\delta_w\) for the error at \(w\)
and \(\delta=\delta_{w_0}\) for the least error.

At \(w_0\) compare a triple to one with a step \(h\) added
to one residue and subtracted from a second. Every two residues
are independent uniform, so any two of the three distributions of
\(f_i(x+h)-f_i(x)\) on independent uniform arguments agree
with probability at least \(1-2\delta>5/9\). They have a common
strict majority value \(\lambda(h)\). Indeed each maximum is at
least the agreement probability. With different strict majorities
of masses \(p,q\), agreement is at most
\(p(1-q)+q(1-p)<1/2\).

Let \(e_i(h)\) be the minority masses and write \(s=\sum_i e_i(h)\).
The sum of the three pair agreements is at most
\[
        3-2s+2\sum_{i<j}e_i(h)e_j(h)\le3-2s+2s^2/3 .
\]
Since \(s<3/2\) and the sum exceeds \(5/3\), we get \(s<1\).
If \(\lambda(h+k')\ne\lambda(h)+\lambda(k')\), for each
function its three minority probabilities at \(h,k',h+k'\)
would sum to at least one by telescoping a first difference.
Summing over the three functions contradicts the last bound.
Thus \(\lambda\) is additive, multiplication by an even
scalar modulo eight since \(F\bmod2\) is constant.

Compare \(w\) with \(w_0\), shifting \(a\) by \(X_{w_0}-X_w\).
Whenever \(G_w-\lambda(X_w)\) differs from its value at
\(w_0\), the original test, shifted test and first difference
cannot all agree. Hence \(\delta_w\ge1-\delta-e_1\ge1-3\delta\).

### At least four test vertices disagree

On the test cube \(G_w-\lambda(X_w)\) cannot be constant.
Here and below the scalar of the homomorphism is also denoted
by \(\lambda\). The signed log has odd linear coefficients,
adjacent coefficients two and distance-two coefficients four
modulo eight. If the residual were constant, comparison of
adjacent coefficients modulo eight and interior linear
coefficients modulo four would give respectively
\[
 d_i+d_{i+1}=\lambda/2\bmod2,\qquad
 d_{i-1}+d_i+d_{i+1}=\lambda/2\bmod2 .
\]
These force the first and last mask bits on the test to vanish,
then both interior bits as well. The test intersects the mask.

Subtracting the value at \(w_0\) leaves a nonzero multilinear
function of degree at most two over \(\mathbb Z/8\). Fix all
variables outside a highest-degree nonzero monomial. Its
coefficient survives in every such restriction and is the
alternating sum on that subcube. Thus at least four of the
sixteen vertices disagree. The mean error is at least
\((4(1-3\delta)+12\delta)/16=1/4\), a contradiction. This
proves the \(2/9\) bound with arbitrary representatives.

### Return to uniform words

Choose each representative uniformly within its own residue
and average the preceding inequality. Each interval's actual
relative count is \(1+\epsilon_i\) with \(|\epsilon_i|\le1/16\)
and mean correction zero by (1). To recover the distribution
on all words, weight the uniform residue experiment by
\(\prod_i(1+\epsilon_i)\). Its minimum is at least \((15/16)^3\).
Its mean is at most \(1+1/4096\) since the three compensated
residues are pairwise independent at each test setting.
Consequently the conditioned error is at least
\[
          (2/9)(15/16)^3/(1+1/4096)=750/4097 .
\]
The exterior was arbitrary, so averaging over the exteriors
with their conditional weights proves (2).

## Checks and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinbands.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinbands.py)
checked 21,024 direct folds, 252 target counts and 66 squared
masses, including the longer intervals at both ends. One extra
digit failed 5,256 separability checks. Fourteen middle settings
showed the exceptional singleton at a free last sign. The
compensation test compared 3,840 settings at first, interior and
last test positions, using direct spin outputs. The 960 local
coefficient cases attained minimum weight four. All 1,507
placement checks passed. The initial stability argument used
only one derivative majority and a single discrepant vertex.
Independent paper review supplied the four-vertex and
three-distribution refinements. The two runs including both
arithmetic bounds took **.53 M4 CPU seconds**, .56 summed wall,
peak RSS 19,529,728 bytes.

For \(K=166490646\) and a fixed suffix of one through 128 signs,
(1) gives completion through **55,496,839** digits and relative
error below \(1/16\) through **55,496,837**. Formula (2) holds
through **10,405,655** digits, extending the
[earlier exact obstruction](quadratic_line_radius_strip_singular_grid_cmspinprefix.md).
These results concern raw words. A failure fraction on words
does not directly price the parity error on random starts.
At lag 22 the requested signed address has \(K-25=166490621\)
free digits. Direct completion at that precision, selection
by content and a way to count the completions modulo two
within the [answer budget](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
remain open.
