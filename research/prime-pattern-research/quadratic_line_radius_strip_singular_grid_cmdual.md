# Pulling a single signed parity back through the entire transfer

## Protocol · 2026-12-19

The [degree calculation](quadratic_line_radius_strip_singular_grid_cmspread.md)
prices a dense forward polynomial. Instead request
only the sum of its coefficients on one signed address.
Use \(v=1+u,\ X=v(1+v)^5,\ Q=2^n\). Write \(T(v)\)
for the compositional inverse of \(v(t)\). Predict
\[
 [t^Q] e_j R_{h,w} =
 [u^{-j\bmod Q}] R_{h,w}(T(1+u))\bmod (1+u)^Q.
\]
Here the right side means reduce before extracting
the coefficient. Test the sign, the substitution and
the boundary \(j=Q\). Reject on any mismatch with a
direct expansion using the two odd-square series.
Include \(j=1\) on the actual five-witness selection
at even steps and all signed residues. Compare with
integer counts. Check one-step pullback against the
explicit forward operator, including shifts.

For arbitrary signed input shifts \(g\), the mask
at output \(w\) is \(R_{h,w/g}\). Predict the rank
of the matrix over \(j,g\) is exactly the number of
distinct signed classes with a triangular shift below
\(Q\). For such a class of first shift \(c\), predict
a least binary linear recurrence of length \(Q-c\)
in \(j\), and at least \(2^{\operatorname{popcount}(c)}\)
nonzero bits in one period. Sum these bounds over the
full signed group and over the subgroup retaining the
long prefix of the scheduled starts. Test the bounds
on all shifts, including the empty classes. Compare
the actual support with the minimum, and test whether
a shorter period or the leading triangular monomial
alone can reproduce the scalar answer.

Use \(1\le n\le6\) first, then \(7\le n\le9\) at
depths \(1\le h\le5\). Time the complete finite
checks together, keeping the new heights separate.
Use no sieve, fitted model, production powers or
accelerator. Price the single column at the true
sparse origin as well as the aggregate map. Distinguish
a lower bound for an explicit linear functional from
the cost of the one requested coefficient.

### Restricted input rows after the first replay

The all-index tests above passed through \(n=9\).
Restrict both coordinates. Use only \(j=1\bmod q\),
\(q=2^s\), and effective signed masks \(w=1\bmod4q\).
This includes the original input \(j=1\) and the
scheduled prefix with \(s=166094307\). Predict the
restricted rank equals the number of first shifts
\(c\) with \(c+q b_s<Q\), where \(b_s+1\) is the
first \(m\ge1\) with \([t^{mq}](X+Y)/L=1\).
Prove \(b_s<14q\) using \(7y^2\) and bound the
weight of each restricted row. Include all
\(0\le s\le\min(h,n)\) in the original windows.
Compare the same prediction to \(n=10\) using just
the restricted tests. Use norm counts independently
for the first hit and the explicit witness through
\(s=5\). Test witness lifting and avoidance of seven
through \(s=64\). Count failures if the shift by
\(b_s\) is ignored. Check the ranks for odd \(j\)
when all addresses are present as a separate control.

Extend the same test to each residue \(\rho=c\bmod q\)
separately, replacing \(mq\) in the first-hit search
by \(mq-\rho\). The lifting target becomes
\(7y^2+1+8\rho=0\bmod8q\). Check all \(q\) choices
through \(s=5\), then the two endpoints for the
larger lifting tests.

## A cyclic coefficient instead of a terminal polynomial

Work over \(\mathbb F_2\). Recall \(D=X+Y=e_1\),
\(e_j=(1+v)^j v,\ X=\Delta(t),\ Y=\Delta(t^5)\).
Both \(v\) and \(T\) start with a linear term of
coefficient one. The logarithmic derivative of \(X\)
gives
\[
           \frac{dt}{t}=\frac{dv}{v(1+v)},\qquad
                         D\,dt/t=dv.
\]
Let \(A_w(v)=R_{h,w}(T(v))\). The coefficient at issue
is the residue of \(t^{-Q}e_j R_{h,w}\,dt/t\).
In the \(v\) coordinate, \(T(v)^{-Q}=v^{-Q}+O(1)\)
by Frobenius. It follows that
\[
 \boxed{[t^Q] e_j R_{h,w}
     =[v^{Q-1}](1+v)^{j-1}A_w(v)
     =[u^{-j\bmod Q}]\big(A_w(1+u)\bmod(u^Q+1)\big).}       \tag{1}
\]
In the last expression take the unique representative
of degree below \(Q\). Indeed \(v^Q=1+u^Q\) and the
highest coefficients in the two bases are equal.
At \(j=1\) the numerator disappears altogether.
For a shifted input \([g]e_j\) to the [transfer](quadratic_line_radius_strip_singular_grid_cmdyadic.md),
use \(w/g\) in (1). This follows by multiplying
\(F\) by \([g]\) before extracting the output.

For one step and \(M=2^h\ge2\), a term \([g]e_j\)
contributes at \(w=g\) for odd \(j\) and at \(w=-3g\)
for every \(j\). There are no other contributions.
The masks at \(1,-3\) start with \(1+t,\ t\)
respectively, and the next shift is three. Thus one
can sum the last step using just two shifted parities.
For many steps (1) gives the precise functional to
which this reduction leads.

## Rank, period and support with all input indices

Let \(y\) be the representative of the signed mask
of least absolute value and \(c=(y^2-1)/8\).
Its leading coefficient survives the change to
\(v\). As the signed mask varies, the \(c\)'s are
exactly \(T_a=a(a+1)/2,\ 0\le a<M\). The matrix
of (1) with rows indexed by the shifted masks and
columns \(1\le j\le Q\) therefore has rank
\[
            \min\big(M,\lceil(\sqrt{8Q+1}-1)/2\rceil\big).
\]
The nonempty rows have distinct leading orders in
\(v\), and the cyclic coefficient transformation is
invertible. On just the odd columns the rank is one
less for \(Q\ge2\). Indeed taking these columns
amounts to retaining odd powers in \(v\) and halving
their indices after subtracting one. A first shift
\(c\) gives new order \(\lfloor c/2\rfloor\). For
even \(c\), the next term is present since
\(T(v)=v+v^2+O(v^3)\), \(1/L(T)=1+v+O(v^2)\),
and shifts within a class agree modulo \(M\).
These orders are distinct except at zero and one.
The relation comes from \(\sum_w R_{h,w}=1\).

For each individual row the shortest binary linear
recurrence in \(j\) has length \((Q-c)_+\). Indeed
a cyclic shift acts by a power \(u^{\pm1}\) on its
word. The minimal polynomial divides
\(u^Q+1=(1+u)^Q\), and multiplying by \(1+u\)
increases its exact order by one. Consequently
a nonempty row has least period the least power of
two at least \(Q-c\).

A word with exact order \(0\le c<Q\) at \(u=1\)
has at least \(2^{\operatorname{popcount}(c)}\)
nonzero coefficients. To see this, write it as
\(P+u^{Q/2}S\) in two halves. For \(c<Q/2\)
the word \(P+S\) has order \(c\) and weight at
most the original. For \(c\ge Q/2\) the halves
coincide and each has order \(c-Q/2\). Induct
from \(Q=1\). The bound is attained by \((1+u)^c\).

For \(\ell=\min(h,\lfloor(n+1)/2\rfloor)\) all
first \(2^\ell\) shifts are visible and permute
the residues modulo \(2^\ell\). Indeed equality
of two triangular residues would require the even
one of \(a-b,a+b+1\) to be divisible by \(2^{\ell+1}\),
impossible for distinct indices in this block.
Among the effective masks \(w=1\bmod 2^{p+2}\),
\(0\le p\le\ell\), the total support across the
rows is at least \(3^{\ell-p}\). These are exactly
the shifts zero modulo \(2^p\). Sum the weight
bound over the free low bits of \(c\).

## Restricting both coordinates

Use only \(j=1\bmod q,\ q=2^s\le\min(M,Q)\).
In the cyclic word the retained positions have
exponent \(q-1\bmod q\). For the change \(v=1+u\)
they see exactly the terms in the same class in
\(v\), since \((1+u)^{qk+r}=(1+u^q)^k(1+u)^r\)
for \(0\le r<q\). Write
\(\Lambda_q A=\sum_{i\ge0}[v^{qi+q-1}]A\, v^i\).
The restricted row is the cyclic word of
\(\Lambda_q A_w\) at length \(Q/q\).

All shifts \(K_x=(x^2-1)/8\) within the mask agree
modulo \(q\). For \(\rho=c\bmod q\) put
\[
 B_\rho(v)=T(v)^\rho/L(T(v)),\qquad
          b_\rho=\operatorname{ord}_v\Lambda_q B_\rho.
\]
The identity \(\Lambda_q(BJ^q)=(\Lambda_q B)J\)
gives
\[
 \Lambda_q A_w=(\Lambda_q B_\rho)
       \sum_{x=w\bmod4M}T(v)^{(K_x-\rho)/q},
 \qquad \gamma_w:=\operatorname{ord}_v\Lambda_q A_w
                  =b_\rho+\lfloor c/q\rfloor.                 \tag{2}
\]
The leading exponent of the last sum occurs once.
For each **fixed** \(\rho\) the restricted rank is
therefore exactly the number of \(\gamma_w<Q/q\).
For any such row the recurrence length is \(Q/q-\gamma_w\)
and the support is at least
\(2^{\operatorname{popcount}(\gamma_w)}\).

### A uniform bound using the label \(7y^2\)

The first \(m\ge1\) with \([t^{mq-\rho}]D/L=1\)
is exactly \(b_\rho+1\). Indeed the coefficient equals
the residue of \(B_\rho(v)T(v)^{-mq}dv\).
The Laurent factor starts with \(v^{-mq}\), followed
by higher powers in steps of \(q\). The system on
the coefficients of \(\Lambda_q B_\rho\) is triangular
with unit diagonal.

Choose \(0<y<4q,\ 7\nmid y\) such that
\[
                  7y^2+1+8\rho\equiv0\bmod8q .
\]
At modulus eight take \(y=1\). In doubling a modulus
\(m_0\ge8\), adding \(m_0/2\) to the odd \(y\)
toggles the required bit and preserves the preceding
ones. The resulting \(y\) and \(4q-y\) are both
solutions, and seven cannot divide both. For this
choice \(m=(7y^2+1+8\rho)/(8q)\le14q-6\).
By the [norm identity](quadratic_line_radius_strip_singular_grid_cmappell.md)
the bit at \(mq-\rho\) is one. Removing powers of
five leaves seven times a square coprime to 35,
so the Legendre symbol is negative and half the
divisor count is odd. Thus
\[
                            0\le b_\rho\le14q-7.                \tag{3}
\]
This witness bounds the first occupied position of
the series. It is a composite mark for \(y>1\).

In particular if \(Q>T_{M-1}+14q^2\), every group
of masks with a given \(\rho\) has full restricted
rank \(M/q\). To count support in that group, fix
\(y_0=1\bmod4\) in the specified class modulo \(4q\).
Writing \(x=y_0+4qz\) changes \((K_x-\rho)/q\)
by \(y_0z+2qz^2\). This permutes residues modulo \(M/q\)
since the difference at two arguments is their
difference times an odd number. Changing to the least
representative preserves this residue. The low bits
of \(\gamma_w\) therefore give every residue modulo
\(M/q\) once, even after the common shift by \(b_\rho\).
The aggregate support is at least \(3^{h-s}\).
Across different \(\rho\) one cannot simply add
ranks. For \(a\ge14q^2\) the successive gaps of
\(T_a/q\) exceed the variation allowed by (3), so
these rows give rank at least \((M-14q^2)_+\) under
the same sufficient visibility condition.

## Application to the scheduled starts

At \(K=166096422,\ n=2K,\ h=166096398\) or
\(166096397\), take \(s=166094307,\ q=2^s\).
The visibility inequality holds at both roots.
Even among \(j=1\bmod q\), on the prefix
\(w=1\bmod4q\), the ranks are \(2^{2091}\) and
\(2^{2090}\). The [scheduled starts](quadratic_line_radius_strip_singular_grid_cmfour.md)
are a subset of this prefix. With \(0\le i<2^{2037}\)
their least representatives are
\[
          w=1+4qA,\qquad A=27+90i,\qquad c/q=A+2qA^2.
\]
Hence the restricted rank on the scheduled rows
alone is exactly \(2^{2037}\). Also
\(\lfloor\gamma_w/2\rfloor\bmod 2^{2037}\) runs
over all residues because its slope is 45 modulo
that power of two. This proves total support at least
\(3^{2037}\) there. On a **single uniformly drawn
start**, the fraction with support at most \(2^a\)
is bounded above by
\[
                   2^{-2037}\sum_{j=0}^a\binom{2037}j.
\]
At \(a=61,768,900\) the base-two logarithms of these
bounds are respectively below \(-1645,-94,-23\).
These statements use exact counting over starts,
without any distributional assumption on primes.

The rank prices sharing an explicit linear map over
arbitrary input coefficients. The weight prices
listing the contributing indices even for one typical
row. In the original problem the input is just
\(e_1\), so neither is a lower bound on random
access to the single bit at \(j=1\).

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmdual.py)
changed from the \(t\) and \(v\) series using the two
triangular matrices of powers of \(X\). Independently
it expanded \(u=1+\sum_{i\ge0}D^{2^i}\) in \(t\).
All 2,304 one-step shifted tests, 126,728 direct
comparisons over two periods, 558 recurrence lengths,
45 full-index ranks and 140 prefix bounds passed.
The 248 integer parents included 62 odd ones.
The opposite cyclic sign failed on 25,388 bits and
the leading monomial alone failed on 25,572.
Of 293 active rows, 248 exceeded the minimum weight
and 57 had periods below \(Q\).

All 63 low-residue norm controls and 118 further
witness lifts passed. At \(s=0,\ldots,5\) the
\(b_0\)'s were \(0,0,1,0,0,5\) and the largest
\(b_\rho\)'s were \(0,0,1,5,7,14\). The restricted
checks through \(n=9\) matched 2,436 sampled rows
and 783 ranks. At \(n=10\) all 320 sampled rows
were visible and all 119 ranks were full. Ignoring
the first-hit shift gave 304 and 83 errors respectively.
All 50 odd-column ranks agreed. An independent
researcher reviewed the pullback and extended the
witness argument to every low residue.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmdual.py
~~~

The first replay took .15 M4 CPU and .16 wall seconds.
The extension including the original replay took .24
CPU and .25 wall. Total **.39 CPU seconds**, .41
summed wall, peak RSS 19,169,280 bytes. No production
powers, accelerator, cloud or model fit. The remaining
question for (2) is direct extraction of its coefficient
at \(Q/q-1\) when \(\rho=0\). Test a cancellation
between \(\Lambda_q B_0\) and the shifted square series
before expanding either of their supports.
