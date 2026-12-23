# Changing the low coefficients while preserving the prize coefficient

There is an exact way around the [regularity assumption](proth_diffusion_weightsparse.md)
in the 83,048,202-term bound. Negative powers in a theta trace let
us prescribe **every coefficient below the cutoff** in the class
\(1\bmod8\) above degree one while adding zero at the selected
prize index. The trace itself is an ordinary polynomial.
The construction has a sharp cost in the size of its theta field.

* To save even one term by this method requires a space of
  conjugates of dimension greater than \(2^{83048202}\).
* To clear the whole low prefix at degrees \(17\bmod24\) requires
  dimension greater than \(2^{166096403}\) and a pole of order
  at least \(2^{166096401}\). The construction attains the minimum
  field level for this clearance.

These are linear dimension bounds. They rule out explicitly storing
a small linear basis of the conjugates for either task. They leave
open an implicit calculation using their special form.
[Replay](proth_diffusion_weightpoles.py)

## Which corrections are allowed?

Set \(L=166096401,\ R=2^L,\ n=L+6,\ B=2^n=64R,\ D=B/2\).
The index \(N=1+928R^2\) satisfies
\[
 N=1\bmod B,\qquad (D-1)^2>N,\qquad (N-1)/B=29B/128.
\]
We use \(T=\Delta(q)\) and the [cyclic theta field](proth_eta_field.md)
of modulus \(D\) over \(k(T)\), with \(k=\overline{\mathbb F}_2\).
Let \(b\) run over positive odd integers below \(D/2\). Write
\(Y_b=\sum_{y\in\mathbb Z,\ y=b\bmod D}q^{y^2}\)
and \(G_b=\sigma_b G\) for the conjugates of one field element.
Consider the correction
\[
                 C(G)=\sum_b Y_b G_b^B .                      \tag{1}
\]
Require \(C(G)\) to be a polynomial in \(T\). Its coefficient at
\(N\) should be zero so adding it preserves the target. We allow
arbitrary Laurent orders in the individual \(G_b\). A sum of any
number of corrections of this form is a single correction by
Frobenius. Smaller dyadic theta fields embed in this one. Their
terms are recovered by adding the \(Y_b\)'s over each smaller class.

Each branch is supported on \(b^2\bmod B\). These classes are
distinct, since two odd square roots agree up to sign modulo
\(B/2\). They exhaust residues one modulo eight. In particular
a negative leading degree cannot cancel between branches.

## A correction for any one position

For \(1<r<B,\ r=1\bmod8\), let \(a^2=r+kB\) for the unique
representative \(0<a<D/2\). Here \(0\le k<B/16\).
Let \(c=a^{-1}\bmod D\). Use the [theta roots](proth_diffusion_scalar.md)
of modulus \(D\) to set
\[
                 G_b=T^{-k} A_{n-1,cb}^{D}.                  \tag{2}
\]
The valuation of the root is \((|cb|_D-1)/2\), using the least
absolute residue. For \(b=a\) it is zero with leading coefficient
one. The corresponding summand starts at \(q^r\). All other
degrees on that branch differ from \(r\) by multiples of \(B\).
For \(b\ne a\) the order of \(G_b\) is at least \(D-k\), so the
branch starts above \(N\). In fact \(D-k>7B/16>29B/128\).

Thus the only term through \(q^B\) is \(q^r\), and the coefficient
at \(N\) vanishes since \(r\ne1\). The trace is rational over
\(k(T)\), integral away from zero and infinity by the root
quadratics, and has no pole at zero. Its coefficients are binary.
This proves polynomiality without expanding the trace. Taking
the sum over the low coefficients to be changed gives any desired
pattern there. Explicitly specifying that list can itself be costly.

## The price of changing even one nonsquare

Let \(D_0\mid D\) be the smallest theta modulus carrying the
combined \(G\). Its conjugates coincide on classes up to sign
modulo \(D_0\). A pole of order \(k\ge1\) at any branch also
occurs at its smallest positive representative \(b_0<D_0/2\).
Polynomiality requires \(b_0^2-kB\ge0\). Thus
\(D_0>2\sqrt B\). Without a pole the low prefix of the correction
is supported entirely on squares, and the [five-state bound](proth_diffusion_weightsparse.md)
still applies to the corrected polynomial.

The orbit length is \(d=D_0/4\) because the group is cyclic of
power-of-two order and \(D_0\) is minimal. Its linear span over
\(k(T)\) has dimension greater than \(d/2\). Indeed a generator
\(\sigma\) satisfies \((\sigma+1)^d=0\). If the dimension were at
most \(d/2\), then \(\sigma^{d/2}+1=(\sigma+1)^{d/2}\) would
annihilate the span, contradicting the orbit length. Since
\(n=2\cdot83048203+1\), even the first possible modulus for a
pole gives dimension greater than \(2^{83048202}\).

## Why removing the filtered prefix requires the full field

It suffices to force a one at a single position \(r<B\) whose
representative \(a\) is at least \(B/8+3\). Its branch needs a
pole of exact order \(k=\lfloor a^2/B\rfloor\), at least \(B/64\).
A larger pole would produce a negative degree and a smaller one
would miss \(r\). At any proper subfield the same pole would occur
at \(a'=B/4-a\), yet
\[
                 a^2-(a')^2=(a-B/8)B/2>B .
\]
That would give a negative degree on a different branch. Hence
\(D_0=D\), which forces dimension greater than \(B/16\).

Here is a witness without a prime distribution estimate. Let
\(b^2=17\bmod B,\ 0<b<D/2\), and \(x=b/D\). Choose a positive
integer \(w\) coprime to 102 so that
\[
         w<\sqrt{B/17},\qquad \|wx\|>1/4
\]
where the norm is distance to the nearest integer. Then
\(r=17w^2=17\bmod24\) and \(a=D\|wx\|>B/8\). The raw two-square
parity is one by the [representation formula](proth_eta.md),
since 17 occurs once and all other prime exponents are even.
The only borderline case \(a=B/8+1\) would give \(r=B/4+1\),
which is 16 modulo 17 at the prize exponent.

To construct \(w\), note that \(b^2>B\) since 17 is nonsquare,
so \(x>2/\sqrt B\). The interval endpoints below cannot occur
because \(x\) is dyadic with odd numerator and large denominator.

* For \(x>1/4\) use 1. For \(1/20<x<3/20\) use 5.
  For \(5/28<x<1/4\) use 7.
* For \(x<1/20\) take the first integer coprime to 102 above
  \(1/(4x)\). The maximum gap is six, so \(1/4<wx<11/20\)
  and \(w<\sqrt B/8+6\).
* For \(3/20<x<5/28\) put \(\epsilon=x-1/6\).
  Take the first integer above \(1/(12|\epsilon|)\) congruent to
  \(\operatorname{sgn}(\epsilon)\) modulo six and prime to 17.
  The gap is at most 12, giving
  \(1/12<w|\epsilon|<1/12+12/60\). Thus the distance of \(wx\)
  to an integer is \(1/6+w|\epsilon|>1/4\).
  Writing \(b^2=17+jB\) gives
  \[
      (12b-B)^2=2448+B(144j-24b+B).
  \]
  The coefficient of \(B\) is divisible by eight and positive,
  since \(2448<B\) is nonsquare. Hence
  \(|\epsilon|>\sqrt8/(12\sqrt B)\), and
  \(w<\sqrt B/\sqrt{32}+12\).

All these bounds on \(w\) are below \(\sqrt{B/17}\) for
\(B\ge2^{16}\). This proves the full-field claim. The proof
uses neither a particular list of corrections nor their separate
pole orders.

## Direct experiments

For \(B=32,64\) the replay recovers all ten complete polynomials
by first multiplying (1) by \(T^{kB}\). The numerator has degree
at most
\[
             (D^2/4-1)/3+BD(D/4-1)/2
\]
from the infinity poles. The replay expands 64 extra degrees,
checks divisibility, then substitutes \(T=\Delta(q)\) back into
each polynomial. All ten isolated their intended low position
and vanished at \(1+B\lfloor29B/128\rfloor\). At \(B=256,512,1024\),
direct expansion at the actual scaled indices checked all 221
choices with zero contributions at those indices.

The witness check lifted 17 at 435 depths between 16 and 512
where \(17\nmid B/4+1\). A separate calculation selected the
corrections for the raw \(17\bmod24\) positions by counting
squares. After clearing the largest pole, reducing the conjugate
matrix at zero gives the following ranks. The largest pole occurs
only once in each of these examples, giving a permutation matrix.
The proof above only needs the weaker half-dimension bound.

| \(B\) | Selected positions | Largest pole | Rank |
|---:|---:|---:|---:|
| 256 | 6 | 14 | 32 |
| 512 | 12 | 31 | 64 |
| 1,024 | 25 | 62 | 128 |
| 2,048 | 42 | 127 | 256 |
| 4,096 | 80 | 254 | 512 |
| 8,192 | 146 | 506 | 1,024 |
| 16,384 | 283 | 1,019 | 2,048 |

The low-priority single-thread M4 replay took 0.0674 internal
CPU seconds, 0.29 wall seconds and 42,205,184 bytes peak resident
memory. No GPU or cloud computation was used. The target bit
and discovery cost remain open.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_weightpoles.py
~~~
