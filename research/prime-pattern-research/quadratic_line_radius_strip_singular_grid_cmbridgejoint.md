# Actual paired terms at one signed address

## Protocol · 2026-12-19

Use the minus component of the [single Cartier variable](quadratic_line_radius_strip_singular_grid_cmbridge.md)
for the scheduled starts \(w=1+2^{s_0+2}(27+90v)\),
\(s_0=166094307,\ 0\le v<2^{2037}\). Lift to the cusp
coordinate \(V=1+u\), where \(X=V(1+V)^5\). Split the
actual forward and backward computations at one monomial
degree, before summing over those degrees. The prediction
is that exponentially many terms are one even after
restricting to the scalar at the chosen address, for all
but an explicitly bounded fraction of this start population.

* Predict the exact degree of the ordinary multiplier
  \(C_i(X)\) is \(Q(i)=\sum_{j\in{\rm bits}(i)}4^j\).
  Test the first sixteen coefficients, then through 31.
  Check the leading degree \(3Q(b)\) in the true state
  after \(2m\) steps at cost \(m+b\), for
  \(m=2,3,5,6\) and then \(8,9\), with \(b>0\)
  divisible by a power of two exceeding \(m\).
  Require no earlier contribution to that degree.
* Predict the opposite factor has a leading coefficient
  counting perfect matchings of the one-bits by edges of
  length one or two, with the lowest adjacent edge absent.
  Test the paired-bit rule through five bit pairs and
  require failures on restoring the forbidden edge.
  Compare full products for small midpoints against the
  divisor counts and test actual projected nonzero terms.
* In the high address bits, prove that each selected
  product has a different leading Boolean monomial.
  Compare a bound obtained from those monomials with
  exhaustive small subcubes, then use exact integer
  inequalities for the scheduled lags 20, 21 and 22.
  Reject any discrepancy. Charge only explicit summation
  in this representation. No prime labels are fitted and
  no production powers or accelerators are needed.

## Result for the actual signed scalar

Take \(K=166096422,\ h=K-a-3\) at root lag \(a\).
Use the [signed trace](quadratic_line_radius_strip_singular_grid_cmbridge.md)
in the square class of the scheduled address. Put
\(V=1+u,\ X=V(1+V)^5,\ D=V(1+V)\). In this note
\(F=F(X,z)\) is the ordinary word with \([5]=1+z\)
before squaring the group labels, at precision \(2^h\).
Let \(C(X,z)=F(X,z)/F(X^2,z)\), and write
\(\Lambda_1\) for the odd section in \(V\).
Use the real forward vector
\[
       A_0=1,\qquad A_{n+1}=\Lambda_1(C A_n).
\]
Write \(K=m+J\). The answer is the coefficient of
\([w]\) in
\[
 \sum_{p=0}^{4^J-1}
       \underbrace{([V^p]A_{2m})\,([V^{4^J-1-p}]F)}_{T_p(z)}.       \tag{1}
\]
Indeed the minus part of the bridge is \([t^{4^K}]D F\).
The differential \(dt/t=dV/(V(1+V))\) cancels \(D\)
in the residue, giving \([V^{4^K-1}]F\), since
\(t=V+O(V^2)\) and \(4^K\) is a power of two.
The identity \(\Lambda_1(FP)=F\Lambda_1(CP)\)
then gives (1). All factors in (1) are fixed by the
problem, with no arbitrary input entries.

For the stated starts the following are lower bounds
on how many **scalar summands of (1) are one** before
the final XOR. The exceptional fraction is over the
uniform starting variable \(v\), with its full original
range. No independence between terms is assumed.

| Lag \(a\) | Forward steps \(2m\) | Nonzero summands at least | Exceptional fraction below |
|---:|---:|---:|---:|
| 22 | 48 | 3,541,559,344,208,804,864,589 | \(2^{-96}\) |
| 21 | 48 | 18,205,828,503,823,387,507,029 | \(2^{-93}\) |
| 20 | 46 | 93,984,015,208,219,162,732,624 | \(2^{-91}\) |

## Exact degrees of the ordinary multiplier

For \(i\ge0\) set \(Q(i)=\sum_{j\in{\rm bits}(i)}4^j\).
Its values increase strictly. Carries give
\(Q(i+j)\ge Q(i)+Q(j)\), with equality exactly on
disjoint bits. The leading terms at the pole of \(X\)
are
\[
        F_i=[z^i]F\ \sim X^{Q(i)/2},\qquad
        C_i=[z^i]C\ \sim X^{Q(i)} .                              \tag{2}
\]
Fractional orders are in the ordinary tower, with the
pole degree of \(X\) normalized to one. Leading
coefficients here are all one.

To prove this, use the [tower coordinates](quadratic_line_radius_strip_singular_grid_cmdyadic.md)
\(u_2=X,\ u_j^2+u_{j-1}u_j=X^{2^{j-1}}\)
and \(s_{j+1}^2+s_{j+1}=u_j+u_{j-1}\), \(u_1=0\).
The pole degree of \(u_j\) is \(d=2^{j-2}\).
For any two branches \(u_j,\widetilde u_j\) at the same
place above infinity, their difference has degree at most
\[
                 d-g(d),\qquad g(d)=(d+2/d)/3.
\]
At \(d=1\) both agree. At \(d\ge2\) subtract the two
quadratic equations. If the difference has degree above
\(d/2\), its square must have degree at most
\(d+d/2-g(d/2)\). This gives the asserted bound since
\(g(d)=d/4+g(d/2)/2\). At degree at most \(d/2\) the
bound follows from \(g(d)\le d/2\).

For \(d=2^l\ge2\) the generator \(s_{l+3}\) has
degree \(d/2\), and differences have degree at most
\((d-g(d))/2\) by the Artin–Schreier equation.
Their \(d\)-th powers therefore agree to a drop
of at least \((d^2+2)/6\). Each depth-\(l\) parent
theta ratio has degree \((d^2-1)/6\).
For \(0\le c<d\), Lucas's theorem for the coefficient
of \(z^{d+c}\) selects exactly one lift per parent with
the top log bit one, weighted by its lower coefficient
at \(z^c\). The child multiplier is \(s_{l+3}^d\).
Replacing all these multipliers by the same branch
changes the sum by terms of degree at most
\(d^2/2-1/2\). The resulting leading term is therefore
that of \(s_{l+3}^d F_c\). At \(d=1\) there is only
one parent and the same conclusion is immediate.
Induction gives the first part of (2).

For the second part, use
\(F_i=\sum_{j=0}^i C_j F_{i-j}^2\). At \(i>0\)
the term on the left has degree strictly below \(Q(i)\).
Among \(j<i\) on the right, exactly the proper submasks
of \(i\) attain \(Q(i)\), by induction. Their number
\(2^{\operatorname{popcount}(i)}-1\) is odd. This proves
the claim, sharpening the earlier quadratic degree bound.

## The true forward state has extreme terms at paired bits

Take \(m=0,2\bmod3\) positive, and \(b>0\) divisible
by a power \(L\) of two with \(L>m\). Then
\[
        \deg_V [z^{m+b}] A_{2m}=3Q(b),\qquad
               v_z([V^{3Q(b)}] A_{2m})=m+b .                    \tag{3}
\]
The [lowest-weight calculation](quadratic_line_radius_strip_singular_grid_cmdyadic.md)
in the \(e_j=D u^{j-1}\) basis gives
\(v_z A_{2m-1}=m\). Indeed \(U(DP)=D\Lambda_1(P)\)
for the even section in \(t\) and odd section in \(u\).
For \(P\) over the binary field this follows by squaring,
since \(DP+t(d/dt)(DP)=D^2(dP/du)\). Extend the
identity coefficientwise in \(z\). Thus the basis after
dividing by \(D\) is \(u^{j-1}\).
The coefficient at order \(m\) contains
\(u\) and has degree at most two. Indeed the zero-excess
sets at these steps are \(2\) or \(2+3\), and at
the same cost only index one can have higher excess.
Changing to \(V=1+u\) preserves the coefficient of
degree one, since a square has no odd term.
The two odd-section operators agree under translation
by one, by writing each polynomial as
\(f_0(V^2)+V f_1(V^2)\).

The term \(C_b\) has degree \(6Q(b)\) in \(V\), and
its coefficient one degree lower vanishes: \(Q(b)\)
is even and all smaller powers of \(X\) drop at least
six degrees. Hence the leading odd section of this
product has degree \(3Q(b)\). No smaller multiplier
against the same leading state reaches it.

For the remaining terms \(\deg_V[z^i]A_n\le 3Q(i)\)
at every step by (2), superadditivity and halving.
A previous cost \(m+c,\ 1\le c\le b\) can reach at
most \((3Q(m+c)+6Q(b-c))/2\). To see this is strictly
smaller, take \(d=L\lceil c/L\rceil\). Since \(d-c<L\)
and \(m+c<d+L\),
\[
 Q(m+c)\le Q(d)+(L^2-1)/3,\qquad
 Q(b)-Q(b-c)\ge Q(d)-(L^2-1)/3 .
\]
The second bound uses the disjoint bits in
\(b-c=(b-d)+(d-c)\). As \(Q(d)\ge L^2\),
\(Q(m+c)<2(Q(b)-Q(b-c))\). This covers every earlier
total cost too, proving both assertions of (3).

## The opposite coefficient at precisely the same split

For \(0\le b<2^J\) let \(p=3Q(b)\). Its binary digits
are equal adjacent pairs copied from \(b\).
Then \(4^J-1-p\) consists of pairs copied from the
\(J\)-bit complement of \(b\).
Use the identity
\(F=\prod_{\ell\ge0} C(X(V^{2^\ell}),z)\).
At cost \(i=1\), \(C_1=X=V+V^2+V^5+V^6\), with
the last two powers attaining binary weight two.
At cost two \(C_2=X+X^4\) has weights below four.
For \(i\ge3\) every exponent has weight strictly
below \(2i\) since \(6Q(i)\le6i^2<2^{2i}-1\).

Thus the backward valuation is at least
\(J-\operatorname{popcount}(b)\). Equality requires
a perfect matching of the occupied bit positions by
edges \((\ell,\ell+2)\) or \((\ell+1,\ell+2)\),
with an odd number of matchings. These are precisely
the edges of length one or two except \((0,1)\).
Edges from the same factor share their upper endpoint,
so any matching is allowed. Separate runs of ones in
the paired complement are separated by at least two zeros.

A run of \(2d\) consecutive vertices away from zero
has \(F_{d+1}\) matchings, with \(F_j\) the Fibonacci
numbers. The leftmost pair may match adjacently, or
the first four vertices must be matched by two crossing
edges of length two. At zero only the second choice
is possible, giving \(F_{d-1}\) matchings for \(d\ge1\).
In particular an initial run of six pairs and all other
runs of one pair give odd parity. For such \(b\) obeying
(3), the **actual product** of the two factors satisfies
\[
                         v_z(T_p)=K+b-\operatorname{popcount}(b)             \tag{4}
\]
provided this order is below \(2^h\).

## Projecting onto the scheduled starts

Set \(s=s_0+1,\ q=2^s,\ M=2^h,\ d=h-s\).
For each lag choose \(m\) as in the table, so
\(J-h\) is one at lag 22 and zero otherwise.
Choose an integer \(k<2^d\), with all its \(d\) bits
one except for a set \(E\) of \(r\) zero positions
from \(0,2,\ldots,2036\). Here
\[
             r=57-m-(J-h)=32,33,34
\]
at lags 22, 21 and 20 respectively. Put
\(b=qk+q-64\). In its \(J\) bits the low six bits
are zero and the remaining zeros are isolated, including
the extra highest zero if \(J>h\). The range \(d>2037\)
separates that extra bit. Thus \(L=64\) is valid in (3)
and the matching rule applies. Since
\(\operatorname{popcount}(b)=K-63\), equation (4)
gives
\[
                         v_z(T_p)=(k+1)q-1<M.                  \tag{5}
\]

Put \(Y=1+z\) temporarily as a group generator.
In the physical coefficient word indexed by powers of
\(Y\), retain any one residue modulo \(q\) and pack its
successive lifts as powers of \(Y^q\).
The resulting word has exact order \(k\) at \(Y^q=1\).
Indeed factor \((1+Y^q)^k\) out of (5). What remains
reduces modulo \(1+Y^q\) to
\((1+Y)^{q-1}=\sum_{i<q}Y^i\), so every packed word
has a unit remaining factor.

Write \(x\) for the \(d\)-bit lift index. At position
\(x\) the coefficient of \((1+Y^q)^l\) is
\(\binom lx\bmod2=\prod_{i\notin{\rm bits}(l)}(1+x_i)\).
Hence the projected summand \(g_E(x)\) has leading
Boolean monomial \(\prod_{i\in E}x_i\) in order of
increasing integer bitmask, with every other term of
strictly smaller mask. In particular no index above
2036 can occur. For the stated starts the low \(s\)
bits of \(\log_5(w)\) are fixed, and the next 2,037
bits are uniform. This follows from
\[
 v_2(w-w')=s+2+v_2(v-v'),\qquad
 v_2(5^i-5^j)=2+v_2(i-j).
\]
Distinct \(E\)'s give distinct degrees \(p\) in (1).

Use all the start bits in the
[wider TF39 population](quadratic_line_radius_strip_singular_grid_cmdeep.md).
There \(w=1+(27+90v)2^{164915749}\) for uniform
\(0\le v<2^{1180597}\). Set \(s=164915748\).
The same valuation identities give 1,180,597 uniform
bits above the fixed ones. There are 590,299 even
positions available, from zero through 1,180,596.
Since \(h-s\ge1180649\), the extra top zero is
separated. The number of occupied bits of \(b\) and
equations (3) through (5) continue to hold.

## Bounding the fraction with few nonzero summands

Choose any 224-element subset \(U\) of the 1,019 even
positions and fix the other input bits. For every
\(r\)-subset \(E\) of \(U\), the leading monomial of
\(g_E\) is preserved: terms with smaller mask cannot
contain \(E\). For every \(S\subseteq U\) of size
at least \(r\), select such an \(E\subseteq S\) and
multiply \(g_E\) by the monomial on \(S\setminus E\).
The resulting leading monomial is \(S\), since the
top masks were disjoint and every smaller mask remains
smaller after taking that union. These functions are
linearly independent and all vanish where no \(g_E\)
with \(E\subseteq U\) fires. Thus the fraction on that
subcube where none fires is at most
\(\epsilon=2^{-224}\sum_{i<r}\binom{224}{i}\).

Now choose \(U\) uniformly. At a fixed start with
\(N\) nonzero selected terms, the chance of covering
at least one is at most
\(N\binom{224}r/\binom{1019}r\) by the union bound.
Below the threshold
\(\lfloor\binom{1019}r/(2\binom{224}r)\rfloor\)
this is at most half. Averaging shows that such starts
have fraction at most \(2\epsilon\). The table uses
integer arithmetic and rounds these upper bounds outward.
It counts terms already equal to one **after projection
to one actual signed coordinate**, including every
cancellation inside each product.

For TF39 substitute 590,299 for 1,019. The table gives
two choices of subcube size, replacing 224 in both
the binomial ratio and the bound \(2\epsilon\). Each
entry \((c,e)\) guarantees at least \(2^c\) nonzero
scalar summands, with exceptional fraction below
\(2^{-e}\), for a uniform root start at that lag.

| Lag | 224 free positions | 100,000 free positions |
|---:|---:|---:|
| 22 | \((365,96)\) | \((80,99596)\) |
| 21 | \((377,93)\) | \((83,99585)\) |
| 20 | \((389,91)\) | \((86,99573)\) |

## Evidence and price

The [replay](quadratic_line_radius_strip_singular_grid_cmbridgejoint.py)
checked all 32 multiplier degrees, 20 initial and two
fresh extreme forward degrees, and 62 paired masks.
Allowing the missing edge changed 23 of the mask tests.
All 192 signed answers agreed with integer counts,
including 86 odd. The six small splits had 1,758
nonzero group products, with 16 selected by the
extreme-degree and matching conditions. All 44 projected
leading-monomial and 84 subcube support tests passed.
These are algebraic checks on overlapping small words.
An independent proof review and checks on 768 synthetic
Pascal coefficients and 510 direct matching masks
agreed. The three original exceptional fractions were
also independently recomputed. The TF39 extension uses
the same argument and separate exact binomial arithmetic.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmbridgejoint.py
~~~

The run used .30 M4 CPU seconds, .32 wall. Replaying
only the extended pricing used .04 CPU seconds and
.05 wall. Including the independent .02 CPU, .04 wall
audit gives **.36 M4 CPU seconds**, .41 summed wall,
peak RSS 19,365,888 bytes. No production powers,
accelerator, cloud or training. The smallest table
entry exceeds \(2^{71}\), already beyond the
\(2^{61}\)-bit allowance for explicitly visiting
the contributing terms. This prices the displayed
split with its indicated monomial basis. Earlier
symbolic summation, changing basis and other splits
can bypass that enumeration. The production cost of
an actual parity answer remains unknown. The next
test is to combine terms with neighboring zero masks
before projecting, seeking a cancellation across the
different leading Boolean monomials.
