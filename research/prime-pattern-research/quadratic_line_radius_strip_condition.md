# Moving affine lines on the signed strip

## Frozen comparison · 2026-12-18

Keep the [coset experiment](quadratic_line_radius_strip_coset.md),
including its prime fraction hypothesis, proof charges and common
sieve. Freeze only the added primes through \(2^{23}\). At each
larger added prime choose a random permitted anchor and a line
through it avoiding the first strike, then replace that line by the
constant anchor if it hits the other strike.

* Predict a half-probability crossing at most 45 arrays of width
  \(2^{17}\) and at most 26 of width \(2^{18}\). Reject each
  prediction if the certified lower bound misses .5 after charging
  priority, false marks and sampling. Also price \(2^{15},2^{16}\)
  and \(2^{19}\), with the fully frozen law as control. Charge
  two deterministic terminal paths including independent replay.
* Use a lattice discrepancy bound for the change of marginal,
  a singular value bound for joint probabilities and a moment
  bound for the exceptional markers. Compare powers of two from
  2 to 64 as clipping thresholds with moments 16, 32, 64 and 128.
  These are deterministic bounds on the same distribution.
* Exhaust the anchor law and compare with direct enumeration of
  clean lines at \(q=7,11,13,17\) for \(2\le n\le5,\ 2n<q\).
  Check degree counts, the discrepancy inequality, the joint
  matrix and the bias on products of two primes. Test the
  signed four-slot progression on unseen toy exponents 21 and 23
  with one moving prime 17 and one fixed prime 7. Compare exact
  single and pair probabilities against enumeration with the
  identical sieve. A failed identity invalidates the projection.
  Use one low-priority local process and no target-sized powers.
  The frozen toy prime 7 has a merged root at exponent 21.
  Count its distinct permitted residues directly.

## Sampling rule

Use the [signed coset definitions and bounds](quadratic_line_radius_strip_coset.md).
Here \(X=2^{166096417},\ A=X-1,\ Y=A/(L\sqrt X)\), where
\(L\) contains the split primes through \(2^{20}\). Signed odd
\(y\) represents \(1+2j\bmod 2Q\) in \([-Q,Q)\). Count prime labels
\(A^2-XL^2y^2\) in \(|y|<(1-2^{-27})Y\). The binary marker uses
the larger interval \(|y|<Y\). The added split primes through
\(2^{26}\) have product \(P=P_0P_1\), with \(P_0\) through
\(B=2^{23}\). Each added prime has two distinct forbidden roots.
Write \(Q=PH\) with \(H\) the first integer above \(Y/P\) equal
to one modulo the primorial through \(2^{20}\).

At each \(q\mid P_0\) choose a constant uniformly from the allowed
residues. At \(q\mid P_1\) take affine coordinates that send the
forbidden roots to 0 and 1. Draw independently at each prime.

1. Choose \(I\) uniformly in \([0,n)\) and \(x\) uniformly from
   \(R=\mathbb F_q\setminus\{0,1\}\).
2. Choose uniformly among \(q-n+1\) slopes through \((I,x)\).
   One is zero and each other slope is \(x/(I-t)\) for a unique
   zero time \(n\le t<q\).
3. If the line hits 1 at an index in \([0,n)\), replace the
   entire local line by the constant \(x\). For nonzero slope
   \(v\) this is the test \((I+(1-x)/v)\bmod q<n\).

Undo the coordinate changes. Combine starts and strides by CRT
as \(u,v\bmod P\), choosing least nonnegative representatives.
Draw fresh independent \(a,b\bmod H\). The sampled indices are
\[
          j_i=(u+Pa+i(v+Pb))\bmod Q .
\]
All sampled residues are clean. Given the local lines, the high
index over \(r_i=(u+iv)\bmod P\) is
\((a+bi+\lfloor(u+iv)/P\rfloor)\bmod H\). Any two such indices
are independent uniform because \(i-j\) is a unit modulo \(H\)
for distinct positions. This argument allows \((P,H)>1\).

With \(C(z)=\sum_{j<Q}c_{y(j)}z^j\) and the same norm-one
tag \(\alpha\) of order \(2^{32}+1\), the requested word is
\[
 [z^{u+Pa}] C(z)\prod_{d<\log_2 n}
     (1+\alpha^{2^d}z^{-(v+Pb)2^d}),\qquad z^Q=1.
\]
It still has a single stride, including after a wrap. As
\(641\nmid Q\), the cyclic prefix inverse still exists.

## The exact marginal correction

Put \(m=n-1\). The number of clean lines is
\((q-n)^2+n-2\), by counting all hits of 0 or 1 and adding
back the \(n(n-1)\) lines hitting both. At slot \(i\) with
value \(x\in R\) there are \(q-2m+C_i(x)\) clean slopes.
The two sets of \(m\) excluded slopes overlap in
\[
 C_i(x)=\#\{(u,w)\in[-i,n-i)^2\cap\mathbb Z^2:
                  w\equiv (x-1)u/x\bmod q\}-1.
\]
The subtraction removes the origin. As \(x\) varies, the ratio
permutes \(R\), so \(\mathbb E_x C_i=m(m-1)/(q-2)\) for every
slot. Uniformly conditioning the two line coefficients on all
slots being clean generally biases the marginal.

In the anchor law each clean line has base weight one after
averaging over \(I\). The constant at \(x\) receives extra
weight \(m-\overline C(x)\), where the bar is the mean over
positions. Indeed at anchor \(i\) there are precisely \(m-C_i(x)\)
choices requiring replacement. Total weight is \((q-2)(q-n+1)\).
The resulting density relative to uniform on \(R\) is
\[
  1+\delta_{qi}(x),\qquad
  \delta_{qi}=(C_i-\overline C)/(q-n+1).
\]
Both \(\mathbb E_x\delta_{qi}=0\) and \(\sum_i\delta_{qi}(x)=0\)
hold exactly. Thus \(D_i=\prod_{q\mid P_1}(1+\delta_{qi})\)
has average \(\overline D\) over slots with every linear term
cancelled. Higher terms survive.

### Lattice bound

For a ratio \(r\in R\), let \(d\) be a shortest nonzero vector
of the lattice \(w=ru\bmod q\) in sup norm, of length \(h\).
Two points in \([0,\lfloor\sqrt q\rfloor]^2\) have the same
value of \(w-ru\bmod q\), hence \(h\le\lfloor\sqrt q\rfloor\).
Both coordinates are nonzero and coprime, since any common
factor divides out modulo \(q\). Counting primitive vectors up
to sign shows at most \(4\varphi(h)\) ratios have this length.

The lattice is the integer points on lines
\(\det(d,z)=kq\). Each line has a unit-spaced integer parameter
along \(d\). In the half-open square of side \(n\), the integer
count differs from the real chord length in that parameter by
at most one. At most \(1+2nh/q\) such lines meet the square.
As a function of determinant the real chord length is unimodal
and at most \(n/h\). Its integral is \(n^2\) by the unit
Jacobian in parameter and determinant. At each positive height
the superlevel set is an interval. Its multiples-of-\(q\) count
differs from its length divided by \(q\) by at most one.
Integrating over heights proves
\[
    |C_i+1-n^2/q|\le n/h+1+2nh/q.
\]
Bounding variance by mean square about this center suffices.

Use bins \((l,u]\) of length \(2^{20}\) between \(B\) and
\(2^{26}\). Partial summation of the same two-class Chebyshev
bound \(|\theta(t)-t/2|\le4.144\sqrt t\) as in the coset
calculation gives
\[
 S_3=\sum_{l<q\le u,\ q\mid P_1}q^{-3}
 \le \frac{(l^{-2}-u^{-2})/4+2.2(4.144)l^{-5/2}}{\log l}.
\]
The boundary terms and integral in the error give
\(4.144(2.2 l^{-5/2}-.2 u^{-5/2})\) before dropping
the negative endpoint. The replay sums the following bound
over bins, rounding up the five required totient sums.
\[
 \sum_{q\mid P_1}\frac{\operatorname{Var}_x C_i}{(q-n+1)^2}
 \le V=\sum_{\rm bins}
 \frac{S_3\sum_{h\le\sqrt u}4\varphi(h)(n/h+1+2nh/l)^2}
 {(1-2/l)(1-n/l)^2}.
\]

Write \(v_i=\sum_q\mathbb E_x\delta_{qi}^2\). Centering over
slots gives \(\overline v\le V\), and the triangle inequality
gives \(v_i\le4V\). Under the uniform product law, terms of
different nonempty prime supports are orthogonal. Removing
the cancelling linear terms and applying Jensen's inequality
to the remaining terms yields
\[
 \chi^2=\mathbb E(\overline D-1)^2
 \le \overline{e^{v_i}-1-v_i}
 \le (e^{4V}-1-4V)/4
 \le 2V^2/(1-4V)=:C .
\]
The middle step uses the chord from 0 to \(4V\).

## Joint flags and nonprime markers

For uniform allowed \(r\bmod P\), let \(p_r\) be the core prime
fraction on its \(H\) representatives. Use the coset bounds
\(0\le p_r\le U=2.684\cdot10^{-6}\), \(s_-=.76788<s<.77061=s_+\)
and
\[
 x=\mathbb E p_r\ge x_0=\frac{.87(1-2^{-27})}{2^{23}s_+}-2^{-100}.
\]
Only the last inequality assumes the original core prime fraction
is at least \(.87/2^{23}\). Let \(\mu\) be the actual marginal
averaged over slots. Cauchy–Schwarz and \(\operatorname{Var}p_r
\le x(U-x)\) give
\[
      \mu\ge x_0(1-\sqrt{C(U/x_0-1)}).
\]

For each frozen residue \(r_0\), first apply the same one-slope
upper sieve on its step-\(2P_0\) progression of length \(Q/P_0\).
The loss in the ideal sum is at most the reciprocal frozen
survival. Then divide by the moving survival to get the mean
over allowed moving residues. The two denominators multiply to
the full survival. The explicit Chebyshev bound gives
\(\log_2 P_0<5318158\). With \(\ell=38487200\) we have
\[
  \mathbb E[p_r\mid r_0]\le
  \frac{7.696031554}{s_-\cdot .31161166(\ell-20)\log 2}
       +2^{-100}< U_0=1.206\cdot10^{-6}.
\]
The endpoint follows from
\(2^{2\ell}(1+\ell\log 2)^2/(s_-Q/P_0)<2^{-100}\).
After tilt the conditional slot average satisfies
\(\mu(r_0)\le U_0+U\sqrt C/2=:U_1\), using variance at most
\(U^2/4\).

At distinct slots \(i,j\) a local pair determines its line.
The matrix of weights on \(R^2\) equals the all-ones matrix
minus the forbidden lines plus the extra diagonal weights.
For fixed row or column at most \(2(n-2)\) lines hit a root
at another position. The diagonal bonus is at most \(n-1\).
Row and column sums are at least \(q-2(n-1)\). Normalize both
sides by inverse square roots of the respective sums. The
top singular value is one, by conditional expectation, and
the second is at most \(3n/(q-2n)\). Indeed the normalized
all-ones term has rank one and the error norm is bounded
by the geometric mean of its absolute row and column bounds.
The normalized matrices tensor over moving primes, so the
second singular value is at most \(\lambda=3n/(B-2n)\).

With conditional slot means \(\mu_i,\mu_j\) at fixed \(r_0\),
the joint prime probability is at most
\(\mu_i\mu_j+\lambda\sqrt{\mu_i(U-\mu_i)\mu_j(U-\mu_j)}\).
This uses the independent high indices, then the singular
value estimate on centered \(p_r\). Average over unequal
pairs. The mean product is at most \(\mu(r_0)^2\), and the
mean square-root term is at most \(\mu(r_0)(U-\mu(r_0))\)
by AM–GM and concavity. After averaging over \(r_0\), the
expected pair count is bounded by
\[
        \binom n2 E\mu,\qquad E=(1-\lambda)U_1+\lambda U.
\]

For false markers the uniform per-slot charge is
\(\eta=(.0004/2^{23}+2^{-45})/s_-\). Even a rare exceptional
set could be overweighted. For \(\beta=n/(B-n)\), use
\(|\delta_{qi}|\le\beta\), the binomial expansion and
\(\mathbb E\delta_{qi}=0\) to get
\[
 \mathbb E D_i^t\le
 \exp\{4V((1+\beta)^t-1-t\beta)/\beta^2\}.
\]
For \(M=2^a\), the tilted debit is at most \(M\eta+
\mathbb E D_i^t/M^{t-1}\) by clipping. Certify the second
term below \(2^{-40}\) by checking
\(6V((1+\beta)^t-1-t\beta)/\beta^2\le a(t-1)-40\).
Here \(4/\log 2<6\). The first four widths use \(M=2,t=64\)
and the last uses \(M=4,t=32\).

## Priority and prices

Use the first nonzero word, debit every unsafe priority event
and verify an extracted prime by the deterministic quarter-power
test and independent replay. For \(J=\binom n2 E\), the
[coset count argument](quadratic_line_radius_strip_coset.md)
gives good-word probability at least \((n-J)\mu\) and unsafe
nonzero probability at most \(J\mu/3\). For \(c\) independent
words the resulting lower bound is
\[
 \frac{n-J}{n-2J/3}
   \{1-[1-(n-2J/3)\mu]^c\}
   -cn(M\eta+2^{-40})-2^{-100}.
\]
The last term covers sampling. Since \(\mu\le U_1\le E\)
and \((n-2J/3)E<1\) at each tested width, the expression
is increasing in \(\mu\). Insert its lower bound. For the
fully frozen control use \(E=U,\ \mu=x_0\) at the lower
endpoint and only \(\eta\) per slot. The replay rounds each
priority recurrence down on a \(10^{-24}\) grid, adding three
grid units per call when checking prior failures to cross.
The following numbers refer to these sufficient bounds.

| Width | Frozen calls | Moving calls | Positions | Previous floor | Crossing floor | Allowed seconds per word |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32,768 | 166 | 161 | 5,275,648 | .498196284 | .500343167 | 114,184–127,987 |
| 65,536 | 88 | 83 | 5,439,488 | .498917084 | .503082488 | 221,488–248,263 |
| 131,072 | 49 | 44 | 5,767,168 | .498145781 | .505977699 | 417,800–468,307 |
| 262,144 | 33 | 25 | 6,553,600 | .494012808 | .507562095 | 735,296–824,190 |
| 524,288 | 61 | 19 | 9,961,472 | .497227416 | .513360288 | 967,316–1,084,281 |

Both primary predictions pass. At width 262,144 the bounds
are \(V<.000519123,\ C<5.401\cdot10^{-7}\), relative
marginal loss below .003199 and \(E<1.354688\cdot10^{-6}\).
At 524,288 the relative loss bound grows to .013419.
The [five-word cube](quadratic_line_radius_strip_cube.md)
uses fewer calls and slots. The present construction retains
a single geometric progression if that restriction cuts
acquisition work.

Selection uses one rank with modulus
\[
 H^2\prod_{q\mid P_0}(q-2)
       \prod_{q\mid P_1} n(q-2)(q-n+1).
\]
It needs at most \(2(82292760)+(\log_2 n)\lfloor47708000/20\rfloor\)
bits, since the modulus is at most \(Q^2 n^{\#\{q\mid P_1\}}\).
Add 128 random bits and round up to whole bytes. Reject the
incomplete last multiple and abort on rejection. The probability
of any such abort is below \(2^{-100}\). At 25 calls the budget
is 648,508,900 random bytes. Include prime generation, root
and inverse preparation, mixed-radix division, one local line
choice and hit check per moving prime, two CRT reconstructions
and field decoding. No fitting or learned inference enters.

The table reserves 75 days for preparation, selection, decoding
and retries, 1 ms per planned position and two complete terminal
paths of 25.722–38.582 days on the same projected T4 model.
At the conservative common \(x_0\), individual uniform tests
still cost [362,941–544,411 modeled T4-years](quadratic_line_radius_strip_coset.md)
including independent replay. The price per word is a required
ceiling. Acquisition time and the core prime-density hypothesis
remain unverified. A decisive follow-up would compute the
weighted coefficient on increasing strips and compare the
scaling of this one-stride mask against the multi-stride cube.

## Exact controls

The [replay](quadratic_line_radius_strip_condition.py) checked
5,693 anchor choices in 14 local cases against exhaustive line
enumeration. For moving primes 11 and 17, the raw and corrected
aggregate \(\chi^2\) at width four were .0028212034 and
.00000369071. This positive residual supplies a counterexample
to exact uniformity for a product of corrected laws.

With the identical surviving residues in the control and sampled
populations, the four-slot signed tests gave the uniform prime
marginals .2102564103 and .1856000000 at exponents 21 and 23.
The joint rates .0468473122 and .0351923810 agreed with direct
weighted enumeration of 851,760 and 2,625,000 arrays. Constant
local lines were grouped by multiplicity. The single moving
prime makes the aggregate correction exact in these two cases.
FLINT primality checks agreed on all 2,918 positive surviving
signed labels. These deterministic controls check the finite
identities and give no estimate of the target density.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_condition.py
~~~

The final M4 replay used .29 user and .03 system CPU seconds,
.35 wall seconds and 45,350,912 bytes peak RSS. Including the
first pass with an overly loose upper check at width 524,288
and a replay before adding the FLINT cross-check, the total
was .76 CPU and .86 wall seconds. No accelerator or cloud
work was used.
