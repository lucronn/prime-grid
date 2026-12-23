"""Check terminal signs, the shorter divisibility witness and the native grid sieve."""
from math import gcd
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz

TARGET = 166_096_406
SIDE = 1024


def bounds(m):
    sigma = (2*m+28)//3
    assert m >= 26 and m % 4 == 2 and sigma <= m
    largest_u = 3+6*(SIDE-1)
    largest_v = 1+6*(SIDE-1)
    assert largest_u**2+1 < 2**26
    assert 2*largest_u+largest_v**2 < 2**26
    assert 2*(m-sigma)+26 <= sigma
    return sigma


def reduced(m):
    sigma = bounds(m)
    wheel = int(fmpz.primorial_ui(251))
    norm_count = norm_live = control_count = control_live = 0
    for i in range(64):
        x = 16*i+(11*i+7)%16
        u = 3+6*x
        a = 1+(u << m)
        for j in range(64):
            y = 16*j+(5*j+3)%16
            v = 1+6*y
            b = v << (m//2)
            n = a*a+b*b
            assert n % 24 == 17 and (v*v+4*u)%8 == 5
            assert (n-1) >> (2*m) == u*u
            assert ((n-1) >> m) % (1 << m) == 2*u+v*v
            prime = bool(fmpz(n).is_prime())
            assert prime == (pow(3,n//2,n) == n-1)
            prefix = pow(3,(n-1) >> sigma,n)
            z = pow(prefix,1 << (sigma-2),n)
            assert z == pow(3,n//4,n)
            match = gcd(a,v) == 1 and (b*z+a)%n == 0
            assert prime == match
            norm_count += prime
            norm_live += gcd(n,wheel) == 1

            # A distinct uniform progression at a comparable binary size.
            h = 1+6*(SIDE**2+SIDE*x+y)
            control = 1+(h << (2*m))
            actual = bool(fmpz(control).is_prime())
            assert actual == (pow(3,control//2,control) == control-1)
            control_count += actual
            control_live += gcd(control,wheel) == 1
    print("m, sigma, norm prime/live, affine prime/live", m, sigma,
          norm_count, norm_live, control_count, control_live)
    return norm_count, norm_live, control_count, control_live


def native():
    with TemporaryDirectory() as directory:
        exe = directory+"/shape"
        run(["rtk","proxy","clang++","-O3","-Wall","-Wextra","-std=c++17",
             "grid_parallel_shape.cpp","-o",exe],check=True)
        output = check_output(["rtk","proxy",exe],text=True)
    print(output,end="")
    assert "survivors=116708 sha256=a1e973d6474033e03ba5558b6ec82174c9aca3e4656a81d0d617121d1df08f2f" in output


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 128
    ctx.threads = 1
    start = process_time()
    power = bounds(TARGET)
    assert power == 110_730_946
    log10two = arb(2).log()/arb(10).log()
    assert (2*TARGET+3)*log10two > 100_000_000
    assert (2*TARGET+26)*log10two < 100_000_009
    results = [reduced(m) for m in (26,30,34)]
    print("Reduced totals",tuple(map(sum,zip(*results))))
    print("Python CPU seconds",round(process_time()-start,3))
    native()
