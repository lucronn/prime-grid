# How far can the final nonzero entries be compressed into runs?

Use any original passing [minimum-spacing cohort](prime_norm_fan_mixed.md)
at any legal slope and slot. Write
\[
 X=2^{332192840},\quad K=2^{166096820},\quad
 F=2^{55535036}W,\quad Z_j=Z_0+F^2j,\qquad 0\le j<n .
\]
Here \(n\) is either integer surrounding \(K/W\). Put
\(e=111070929,\ q=2^e\). The [old odd product](prime_row_shared.md)
had 55,025,866 bits before the [last guard](prime_shared_inverse.md)
74,183,633 and the full \(W\) has 55,025,892 bits. Thus
\[
        2^{111070928}<n,\qquad
 \frac nq\le\frac{2^{26}}{74183633}+\frac1q<\frac{15}{16}.  \tag{1}
\]
For the strict lower bound use \(W\le2^{55025892}-1\)
before rounding. This fixes the actual dyadic precision.

Let \(r_j\) count positive solutions of \(4x^2+3y^2=Z_j\).
Use zero outside the cohort on the circle modulo \(q\).
A run here is an interval of integer parameters \(t\)
whose indices
\[
                       j(t)=at^2+bt+c\bmod q               \tag{2}
\]
all have \(r_{j(t)}>0\). Coefficients are arbitrary integers.
This allows any starting position, stride and quadratic
reference, including a different reference for every run.
A run of **odd** counts is also such a run. Count distinct
labels, so revisiting the same one gives no extra coverage.

* At most \(2^{55535470}-1\) distinct indices occur in
  one run. In the unpermuted index order with any fixed
  stride, fewer than \(2^{41}\) suffice as an upper bound.
* Every cohort has more than \(n\,2^{-146}\) occupied
  labels. Thus even after combining all rows, storing
  the nonzero count support as a union of these runs
  requires more than \(2^{55535312}\) runs.
* Under the original six-read law, a search relying on
  a complete odd-support cover of at most \(R\) such
  runs in each cohort it uses has discovery probability
  at most \(6lR\,2^{55535470-111070928}\), where
  \(l=2^{21}-1\). In particular at least
  \(2^{55535433}\) runs must be allowed for half odds.

These statements concern runs made entirely of true
support positions, with the stated zero padding. Even
if the representation is chosen after inspecting the
whole cohort the bounds apply. Signed pieces that
include unsupported positions and cancel elsewhere,
implicit evaluation of an entry, a continuation outside
the requested interval, and target-dependent selection
of a few subruns of a larger support are separate tasks.

## Two triangular windows

Put \(Q_0=q/\gcd(a,q)\) and suppose \(Q_0\ge2^{20}\).
This includes every actual mixed row in unit-stride
parameter order, by the [content bound](prime_norm_merge_transport.md).
Let \(L=q/32\), and place a triangular function at
\(z=q-L\):
\[
          B(j)=\max(0,1-|j-z|_q/L).
\]
Here \(|\cdot|_q\) is circular distance. The positive
part lies entirely above the last index by (1).
Writing \({\rm e}(x)=\exp(2\pi i x)\), its discrete
Fourier coefficients in the expansion in
\({\rm e}(hj/q)\) are
\[
 \widehat B(h)=\frac{{\rm e}(-hz/q)}{qL}
               \left|\sum_{v=0}^{L-1}{\rm e}(hv/q)\right|^2 .
\]
This follows by counting differences in the interval.
Their absolute values sum to one, the constant term
is \(1/32\), and nonzero frequencies divisible by 32
vanish. Every remaining frequency has
\[
          Q=q/\gcd(ha,q)=Q_0/\gcd(h,Q_0)\ge2^{16}.
\]

Suppose \(2H-1\) consecutive parameter values avoid the
positive part of \(B\), for \(H=2^{55535469}\).
Translate their center to zero in (2). Take the average
at \(t=u-v\) for independent \(0\le u,v<H\). For any
active nonzero \(h\) expand
\({\rm e}(hat^2/q)={\rm e}(At^2/Q)\), \(A\) odd,
by Fourier series modulo \(Q\). Each normalized
coefficient has magnitude at most \(\sqrt{2/Q}\).
Indeed square its absolute value and sum over the
difference of two parameters. The inner linear sum
vanishes unless \(2A\) times that difference is zero
modulo \(Q\), leaving just two differences.

The quadratic phase has period \(Q/2\) since \(4\mid Q\).
Only even frequencies occur. Put \(D=Q/2\). Taking absolute
values after averaging over \(u,v\) bounds the response by
\[
 \sqrt{2/Q}\sum_{s=0}^{D-1}
   \left|\frac1H\sum_{u=0}^{H-1}
           {\rm e}\big((hb/q+s/D)u\big)\right|^2
 \le \sqrt{2/Q}\frac{D\lceil H/D\rceil}{H}
 =\max\left(\sqrt{2/Q},\frac{\sqrt{Q/2}}H\right).
\]
Orthogonality retains only pairs equal modulo \(D\),
and the ceiling simplifies since both lengths are dyadic.
This is at most \(1/32\), including \(Q=q\). Thus the
weighted average of \(B(j(t))\) is at least
\(1/32-(31/32)/32=1/1024\). This contradicts the assumed
avoidance. Hence a run has length below \(2H\).

## Small quadratic period and linear orders

When \(Q_0<2^{20}\), passing to a step divisible by \(Q_0\)
keeps the quadratic term constant modulo \(q\). Among
the 33 multiples \(0,bQ_0,\ldots,32bQ_0\bmod q\), two
have circular distance at most \(q/33\). For some
\(1\le k\le32\), increasing \(t\) by \(d=kQ_0\)
changes the index by a fixed centered integer \(\delta\)
modulo \(q\), with \(|\delta|\le q/33\).

If \(\delta=0\) the entire sequence has at most \(d\)
distinct entries. Otherwise every \(d\)-th entry inside
a run follows an **ordinary integer** progression of step
\(\delta\). A modular wrap would require two entries in
\([0,n)\) separated by at least \(q-q/33>n\).

Choose a prime \(p=2\bmod3\) between \(2^{34}\) and
\(2^{35}\) with \(p\nmid F\delta\). For this small
modulus the [explicit progression bound, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)
gives a sum of \(\log p\) over that class exceeding
\(2^{33}-3\cdot2^{34}/160>e\log2\), using even the
weakened endpoint error \(x/160\). Such primes all
exceed the last wheel prime. Their product exceeds
\(q>|\delta|\), so one is available. No enumeration
of the primes is needed.

Among any \(2p\) consecutive labels of step \(F^2\delta\)
there are two divisible by \(p\) at positions \(p\)
apart. Their difference has valuation one at \(p\),
so at least one label has valuation one. At an inert
prime, \(4x^2+3y^2=0\bmod p\) requires both coordinates
zero modulo \(p\), since \(-3\) is a nonsquare. This
excludes such a label from the support. The original
run thus has length below \(2pd<2^{61}\). At \(a=0\)
one has \(Q_0=1\), giving the sharper \(2^{41}\).

## Many distinct occupied labels in every cohort

The mixed count gives \(C=\sum r_j>n\). To bound the
second moment without a prime-density model put
\(\chi=\chi_{-3}\). A split prime here means
\(p=1\bmod3\). For a label \(Z\) set
\[
             T(Z)=\prod_{p^\nu\parallel Z,\ p\ \mathrm{split}}(\nu+1).
\]
By the [positive norm formula](quadratic_line_radius_strip_riesel.md)
\(r_j\le T(Z_j)/2\). Any odd inert exponent gives zero.
The division by two uses the original labels, which are
31 modulo 96.

### Counting small products with repetition

Write \(k\) for the number of split prime occurrences
with multiplicity and \(m=\lfloor k/3\rfloor\).
Choose an \(m\)-subset of occurrences uniformly. When
\(k>0\), its product \(d\) has expected logarithm at
most \((\log X)/3\). Since \((\log X)/(3\log n)<.997\),
a fraction exceeding .003 have \(d\le n\) by Markov.
At \(k=0\) the empty subset always works.

For each prime exponent \(\nu\) the multiplicity cost
of picking \(i\) copies satisfies
\[
       \frac{(\nu+1)^2}{4^\nu}\binom{\nu}{i}\le(9/8)^i .
\]
Check \(\nu=0,1,2\) directly. At three the left maximum
is \(3/4\) and successive maxima multiply by at most
\((\nu+2)^2/(2(\nu+1)^2)<1\).
Thus any one product of \(m\) occurrences is produced
by at most \(4^k(9/8)^m/T(Z)^2\) subsets.

Also \(\binom{k}{m}\ge(27/4)^m/(3m+1)\), by taking the
mode of a binomial variable of parameters \(3m,1/3\).
Comparing good subsets with the maximum multiplicity,
using \(4^k\le16\cdot64^m\) and
\(11(8/9)(27/4)=66\), gives
\[
 T(Z)^2 \le
   \frac{16}{.003}(3m+1)(32/33)^m
       \sum_{\substack{d\mid Z,\ d\le n\\p\mid d\Rightarrow p\ \mathrm{split}}}
             11^{\Omega(d)}
 \ <\ 2^{18}\sum_d 11^{\Omega(d)} .                       \tag{3}
\]
The last sum has the same restrictions. The factor
\((3m+1)(32/33)^m<38\) by the ratio of consecutive
terms and direct checks through \(m=34\).

### The reciprocal sum

Each divisor in (3) is prime to \(F\) and has all
primes above \(B=2^{21}\). It occurs on at most
\(n/d+1\le2n/d\) of the labels. Take \(s=1+1/\log n\).
Extending to all products over split primes above \(B\)
bounds the resulting reciprocal sum by
\[
 \sum_{\substack{d\le n\\p\mid d\Rightarrow p>B,\ p\ \mathrm{split}}}
    \frac{11^{\Omega(d)}}d
 \le \exp(1)\prod_{\substack{p>B\\p\ \mathrm{split}}}
    (1-11p^{-s})^{-1}
 <2\exp(1)
   \left(\frac{\zeta(s)L(s,\chi)}{P_B(s)}\right)^{11/2},    \tag{4}
\]
where \(P_B\) is the complete product for \(\zeta L\)
through \(B\). Indeed the linear terms in the logarithm
match at split primes, and the other factors of \(\zeta L\)
are at least one. The sum of the higher terms charged
on the left is at most \(121/(2(B-11))<\log2\), by
summing \(p^{-2}\) over all integers above \(B\).

The coefficients of \(\zeta L\) are nonnegative. Keeping
all integers through \(B\) and using the [split-sieve
harmonic estimate](prime_norm_sections_sieve.md) gives
\[
 P_B(s)\ge B^{1-s}\big(L(1,\chi)\log B-1\big)>7.7.
\]
Also \(\zeta(s)\le1+\log n<77000000\), and the
alternating series gives \(L(s,\chi)\le1-2^{-s}+4^{-s}<.751\).
The quotient in (4) is below \(2^{23}\), making (4)
less than \(2^{129}\). Therefore
\[
           \sum_j r_j^2 < 2^{18-2+1+129} n=2^{146}n .
\]
Cauchy's inequality proves
\(\#\{j:r_j>0\}\ge C^2/\sum r_j^2>n\,2^{-146}\).
This holds for **every** such cohort. It also implies
that a uniform point puts probability at most
\(2^{73}\sqrt{|E|/n}\) on any set \(E\) of labels.
It gives no prime lower bound for a prescribed cohort.

## Charging the actual six reads

A run covers fewer than \(2^{55535470}\) occupied
labels, so the second moment proves the count-support
claim. In ordinary index order, allowing arbitrary
strides, more than \(2^{111070741}\) runs are needed.

For parity, fix the slope and an accepted residue modulo
\(W\). Both guard tests are constant there. Under the
[original sampler](prime_norm_budget.md), conditional
on a successful draw of this residue, the target is
uniform on the \(n\) positions. Every prime has one
positive point, hence is in the odd support. In a cohort
whose **entire** odd support admits an \(R\)-run cover
there are fewer than \(R2^{55535470}\) such positions.
If no such cover exists, the cohort contributes zero
to the event of finding a prime via cohorts with this
property. This conditioning averages over the actual
residue law and permits a different cover in each cohort.
A union bound over six reads and all \(l=2^{21}-1\)
slots proves the stated probability bound. The same
union bound applies to a list of runs fixed independently
of the remaining index, even without complete coverage.

For \(R=95662144<2^{27}\) the bound is below
\(2^{-55535407}\). Even free preparation and perfect
execution would require \(R>2^{55535433}\) to reach
half odds on the six reads. This comparison treats an
entire run as a unit. It does not equate a lookup in
a prepared table with the cost of preparing that table.
The [mixed inverse construction](prime_norm_merge_transport.md)
has separate charges for both. None of the counting or
success upper bounds here invokes GRH.

## Allowing arbitrary values in the padding

An implementation might continue its table arbitrarily
on \([n,q)\). In a run now require only that every
**in-range** entry belongs to the true support, and
credit distinct in-range indices. Even with this freedom
one run covers fewer than \(2^{55535496}\) actual labels.

### Missing progressions inside the cohort

Use \(p=74183663\), an inert prime exceeding every prime
of \(F\). The [small replay](prime_norm_merge_padding.py)
checked every odd potential divisor up to its square
root, and independently checked its primality with FLINT.
This prime is used only in the argument.

For \(d=p,p^2\) let \(j_d\in[0,d)\) be the first index
with \(d\mid Z_j\). There is one residue since \(F\)
is a unit modulo \(d\). Let \(m_d\) be its multiplicity
in \([0,n)\). Use the coordinate
\[
                  u_d=(j-j_d)d^{-1}\bmod q .
\]
The interval \(0\le u_d<m_d\) maps exactly to the
actual multiples, as the ordinary indices there have
no wrap. In particular the single progression
\(Z_j=p\bmod p^2\) would give a forbidden interval in
a translated \(u_{p^2}\) coordinate. A wider test
uses all \(p\)-multiples and subtracts the exceptions.

Set \(L_1=q/2^{29}, L_2=q/2^{34}\). Write
\(B_L(u;z)=(1-|u-z|_q/L)_+\) and use
\[
 B_*(j)=B_{L_1}(u_p;L_1-1)
      -2B_{L_2}(u_{p^2};\lfloor m_{p^2}/2\rfloor).
\]
By \(2^{26}<p<2^{27}\) and (1),
\(m_p\ge 2L_1\) and \(m_{p^2}\le L_2\).
The first triangle is positive only on actual multiples.
Every one of those admitting a positive point must be
a double multiple by inertness. The second triangle
there has height at least \(1/2\). Thus \(B_*\le0\)
on every allowed index, including all padding.

The constant coefficient is \(2^{-29}-2^{-33}\)
and the sum of absolute coefficients is at most three.
Odd affine changes preserve the frequency valuations.
Active nonzero frequencies have valuation at most 33.
For \(Q_0\ge2^{100}\) we therefore have \(Q\ge2^{67}\)
in the two-window calculation. With \(H=2^{55535495}\)
the response at each such frequency is at most
\(2^{-31}\). The average of \(B_*\) on any translated
difference window is at least
\[
             2^{-29}-2^{-33}-3\cdot2^{-31}>0 .
\]
This forces an actual forbidden position before a run
can reach \(2H-1\) terms.

### Controlling wraps without fixing the padding

For \(Q_0<2^{100}\), take \(2^{38}+1\) multiples
of \(bQ_0\) in the circular pigeonhole argument.
The extracted step is \(d=kQ_0<2^{138}\) with
\(k\le2^{38}\) and \(|\delta|<q/2^{38}\).
Zero step gives at most \(d\) distinct positions.
Otherwise consider each of the \(d\) subsequences.
The gap and the real interval both exceed \(|\delta|\).
Each complete traversal of \([0,n)\) contains at least
\(\lfloor n/|\delta|\rfloor\ge2^{37}\) consecutive
unwrapped positions. As in the linear argument choose
an inert prime in \((2^{34},2^{35})\) prime to the
step. Every unwrapped piece of a successful run has
fewer than \(2^{36}\) actual positions. This excludes
a complete traversal. At most the first and last
partial traversals can occur, giving fewer than
\(d\,2^{37}<2^{175}\) actual positions. This also
proves an upper below \(2^{75}\) in a linear order.

Combining the cases with the second moment and the
six-read calculation gives the following bounds.

| Allowed support representation | Runs needed for all occupied labels in every cohort | Run allowance needed for 50% over six reads |
| --- | ---: | ---: |
| Zero padding, quadratic orders | \(>2^{55535312}\) | \(>2^{55535433}\) |
| Free padding, quadratic orders | \(>2^{55535286}\) | \(>2^{55535407}\) |
| Zero padding, linear orders | \(>2^{111070741}\) | \(>2^{111070862}\) |
| Free padding, linear orders | \(>2^{111070707}\) | \(>2^{111070828}\) |

For free padding and \(R=95662144\), the probability
bound in quadratic orders is below \(2^{-55535381}\).
The six-read column is a necessary capacity for a
successful scheme using complete covers. It is not
a sufficient test for any particular algorithm.

## Signed overlaps in the exact integer count

The run calculation restricts each piece to the true
support. The following separate bound permits false
positions, overlap, negative weights and arbitrary
padding. It applies to the exact **integer** vector.

Use any number of quadratic permutation references
\(g(u)=a u^2+b u+c\bmod q\) with
\[
                   \nu_2(a)\le v,\qquad b\ {\rm odd},
                   \qquad 4\mid a .
\]
All physical rows satisfy this with \(v=111070072\),
and the [regular rows](prime_norm_merge_geometry.md)
allow \(v=1000000\). Translation and odd affine changes
of parameter preserve the valuation, as does the
top-coefficient ambiguity since \(v<e-1\).

Take any constant baseline and a sum of weighted
indicators, each supported on part or all of one
stride cycle in one reference:
\[
 j=g(u_0+d t),\qquad 0\le t<L\le P=q/\gcd(d,q).
\]
A piece of weight \(w_i\) adds that weight to each
of its labels. Allow different \(d,u_0,g,L\) and any
real weights. Charge a repeated turn by its accumulated
weight. If their sum agrees with \(r_j\) on the cohort,
then
\[
 \sum_i |w_i|>
 \begin{cases}
   2^{315} & v=111070072,\\
   2^{55035351} & v=1000000.
 \end{cases}                                               \tag{5}
\]
The result also bounds the number of unit signed
pieces. It need not bound the storage of a few entries
carrying huge coefficients. Linear references,
reconstruction modulo an integer and parity alone
are outside (5).

### A test with zero mean and no dependence on padding

Take the same inert \(p\) and let \(j_*\in[0,p^2)\)
solve \(Z_{j_*}=p\bmod p^2\). There are at least
\(q/2^{55}\) occurrences in the cohort since \(n>q/2\)
and \(p<2^{27}\). Put \(L=q/2^{56}\) and
\[
 V(j)=B_L\big((j-j_*)p^{-2};L-1\big)
               -2^{-54} B_{q/4}(j;q/4)
\]
with inverse modulo \(q\). Both terms vanish outside
the cohort and their means cancel. The first is supported
only on labels with no points. In \([q/8,3q/8)\) the
second triangle has height at least \(1/2\). That interval
has more than \(q/4\) points by the [uniform mixed
discrepancy](prime_norm_fan_mixed.md), since its length
is \(q/4\) and the absolute error is below
\(2^{110815966}\). Thus
\[
              \left|\sum_{j<n} r_j V(j)\right|>q2^{-57}.
\]
The sum of absolute Fourier coefficients is less than
two. All active frequencies satisfy \(\nu_2(h)\le55\)
by the tent zeros. A baseline makes zero contribution.

### Completion on an arbitrary stride

Write \(d=2^s d'\) with \(d'\) odd and \(P=q/2^s\).
A constant cycle has \(P=1\) and trivially satisfies
the resulting bound. For each active frequency the
phase \({\rm e}(h g(u_0+d t)/q)\), up to a constant,
is quadratic in \(t\bmod P\) with leading coefficient
\(ha\,2^s(d')^2\) at modulus \(P\). Its normalized
Fourier coefficients have magnitude at most
\[
 \sqrt{2\gcd(P,ha\,2^s)/P}
       \le \sqrt{2^{56+v+2s}/q}.
\]
To see this, square as in the first triangular argument.
The inner sum vanishes unless the difference times twice
the leading coefficient is zero modulo \(P\).
The normalized Fourier coefficients of an interval of
length \(L\le P\) have absolute sum at most
\(2+\log P<2^{27}\), using \(1/(2|k|_P)\) at nonzero
frequencies and at most one at zero. The contribution
of one unit piece against \(V\) is consequently below
\[
 2^{28}P\sqrt{2^{56+v+2s}/q}
               =2^{28}q\,2^{-(e-v-56)/2}.
\]
The short cycle compensates exactly for the extra
valuation of an even stride. Comparing this with the
required correlation and using the triangle inequality
gives (5). The [replay](prime_norm_merge_signed.py)
includes a control dropping the extra valuation and a
signed reconstruction with real holes and free padding.

