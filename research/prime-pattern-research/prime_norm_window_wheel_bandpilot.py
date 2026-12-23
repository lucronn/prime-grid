"""Run a bounded exact isl oracle on the actual affine norm query."""

from collections import Counter
from ctypes import CFUNCTYPE, CDLL, c_char_p, c_int, c_long, c_ulong, c_void_p
from ctypes.util import find_library
from itertools import product
from pathlib import Path
from time import process_time_ns

from prime_norm_window_wheel_sameband import basis, enumerate_box, low_root, norm


NAMES = ("x","y","xx","xy","yy","i")
LIMIT = 100_000
VISITOR = CFUNCTYPE(c_int,c_void_p,c_void_p)


class Oracle:
    """The isl context is private to one replay and one thread."""
    def __init__(self):
        local = Path("/opt/homebrew/opt/isl/lib/libisl.dylib")
        library = str(local) if local.exists() else find_library("isl")
        if not library:
            raise RuntimeError("This replay needs libisl")
        lib = CDLL(library)

        def bind(name, result, *args):
            f = getattr(lib, "isl_"+name)
            f.argtypes, f.restype = args, result
            return f

        ptr = c_void_p
        self.context = bind("ctx_alloc",ptr)()
        self.release = bind("ctx_free",None,ptr)
        self.reset = bind("ctx_reset_operations",None,ptr)
        self.reset_error = bind("ctx_reset_error",None,ptr)
        self.message = bind("ctx_last_error_msg",c_char_p,ptr)
        self.parse = bind("set_read_from_str",ptr,ptr,c_char_p)
        self.point = bind("set_sample_point",ptr,ptr)
        self.foreach = bind("set_foreach_point",c_int,ptr,VISITOR,ptr)
        self.free_region = bind("set_free",None,ptr)
        self.void = bind("point_is_void",c_int,ptr)
        self.free_point = bind("point_free",None,ptr)
        self.get = bind("point_get_coordinate_val",ptr,ptr,c_int,c_int)
        self.integral = bind("val_is_int",c_int,ptr)
        self.number = bind("val_get_num_si",c_long,ptr)
        self.free_value = bind("val_free",None,ptr)
        assert self.context
        bind("ctx_set_max_operations",None,ptr,c_ulong)(self.context,LIMIT)
        status = bind("options_set_on_error",c_int,ptr,c_int)(self.context,1)
        assert status == 0
        print(bind("version",c_char_p)().decode().strip(), "cap",LIMIT)

    def region(self,request):
        self.reset_error(self.context)
        self.reset(self.context)
        region = self.parse(self.context,request.encode())
        if not region:
            raise RuntimeError(self.message(self.context) or "parser failure")
        return region

    def search(self,request):
        return self.extract(self.point(self.region(request)))

    def points(self,request):
        found = set()
        errors = []

        @VISITOR
        def visit(point, user):
            try:
                item = self.extract(point)
                if item is None or item in found:
                    raise RuntimeError("void or duplicate point")
                found.add(item)
                return 0
            except Exception as exc:
                errors.append(exc)
                return -1

        region = self.region(request)
        try:
            status = self.foreach(region,visit,None)
            if errors:
                raise errors[0]
            if status:
                raise RuntimeError(self.message(self.context) or "enumeration failure")
            return found
        finally:
            self.free_region(region)

    def extract(self,witness):
        if not witness:
            raise RuntimeError(self.message(self.context) or "solver failure")
        try:
            empty = self.void(witness)
            if empty == 1:
                return None
            if empty != 0:
                raise RuntimeError("invalid point status")
            point = []
            for col in range(len(NAMES)):
                value = self.get(witness,3,col)  # isl_dim_set
                if not value:
                    raise RuntimeError("coordinate unavailable")
                try:
                    if self.integral(value) != 1:
                        raise RuntimeError("nonintegral witness")
                    point.append(self.number(value))
                finally:
                    self.free_value(value)
            return tuple(point)
        finally:
            self.free_point(witness)


def coefficients(u,z0,start):
    n0 = low_root(start-norm(0,z0),u.bit_length()-1)
    inv = pow(4*n0+1,-1,u)
    p,q,s,t = basis((2-18*z0)*inv % u,u,9)
    offset0 = ((start-norm(n0,z0))//u)*inv
    a = (t*offset0+u//2)%u-u//2
    b = (-q*offset0+u//2)%u-u//2
    ox,oz = n0+a*p+b*s,z0+a*q+b*t
    coeffs = ((norm(ox,oz)-start)//(u*u),
              ((4*ox+1)*p+(18*oz-2)*q)//u,
              ((4*ox+1)*s+(18*oz-2)*t)//u,
              2*p*p+9*q*q,4*p*s+18*q*t,2*s*s+9*t*t)
    return coeffs,(ox,oz,p,q,s,t)


def fixture(u,z0,period,start,seed,slope,offset,radius):
    coeffs,(ox,oz,p,q,s,t) = coefficients(u,z0,start)
    square = radius**2
    bounds = ((-radius,radius),(-radius,radius),(0,square),(-square,square),
              (0,square),(0,4))
    targets = [4*(offset+5*((seed+i*slope)%period)) for i in range(5)]
    expected = set()
    for x,y,xx,xy,yy in product(*(range(lo,hi+1) for lo,hi in bounds[:-1])):
        # Compute independently from the signed norm and deviations in the monomials.
        value = (norm(ox+u*(p*x+s*y),oz+u*(q*x+t*y))-start)//(u*u)
        value += coeffs[3]*(xx-x*x)+coeffs[4]*(xy-x*y)+coeffs[5]*(yy-y*y)
        for i,target in enumerate(targets):
            if value == target:
                expected.add((x,y,xx,xy,yy,i))
    return coeffs,bounds,expected


def request_builder(coeffs,modulus,target,step):
    expression = str(coeffs[0])+"".join(f" {c:+d}*{name}" for c,name in zip(coeffs[1:],NAMES))
    gate = (f"0 <= {expression} < {modulus} and "
            f"({expression} - {target} - {step}*i) mod {modulus} = 0")

    def request(box):
        edges = " and ".join(f"{l} <= {name} <= {h}" for name,(l,h) in zip(NAMES,box))
        return "{ [x,y,xx,xy,yy,i] : "+gate+" and "+edges+" }"

    return request


def run(oracle,u,z0,period,start,seed,slope,offset,radius,native_first):
    coeffs,bounds,expected = fixture(u,z0,period,start,seed,slope,offset,radius)
    totals = Counter()
    start_ns = process_time_ns()
    request = request_builder(coeffs,20*period,4*(offset+5*seed),20*slope)

    def sample(box):
        witness = oracle.search(request(box))
        if witness is None:
            return None
        assert all(lo <= w <= hi for w,(lo,hi) in zip(witness,box))
        x,y,xx,xy,yy,_ = witness
        if not totals["seen"] and (xx,xy,yy) != (x*x,x*y,y*y):
            totals["spurious first"] += 1
        totals["seen"] += 1
        totals["sites"] += (xx,xy,yy) == (x*x,x*y,y*y)
        return witness

    setup_ns = process_time_ns()-start_ns
    for native in (native_first,not native_first):
        start_ns = process_time_ns()
        if native:
            visited = oracle.points(request(bounds))
            accepted = sum((x*x,x*y,y*y) == (xx,xy,yy) for x,y,xx,xy,yy,_ in visited)
            totals["native ns"] = process_time_ns()-start_ns+setup_ns
        else:
            found,calls = enumerate_box(bounds,sample)
            totals["CPU ns"] = process_time_ns()-start_ns+setup_ns
    totals["native first"] = int(native_first)
    assert accepted == totals["sites"] and visited == found == expected
    assert calls <= 1+12*len(found)
    totals["calls"] = calls
    totals["empty boxes"] = int(not found)
    totals["boxes"] = 1
    return totals


def pilot(oracle):
    try:
        oracle.search("{ [x] : x < }")
    except RuntimeError as exc:
        print("invalid request detected", str(exc)[:80])
    else:
        raise AssertionError("a malformed query must fail")
    totals = Counter()
    for u,period,z0 in product((16,32),(7,11),(0,3,7,11)):
        start = 12*u*u+17+u
        unit = 1+z0%4
        offset = ((unit-17-72*start)*pow(288*u*u,-1,5))%5
        totals += run(oracle,u,z0,period,start,(z0+4)%period,(3*z0+2)%period,
                      offset,2 if z0 == 0 else 1,totals['boxes']%2 == 0)
    print("complete",dict(totals))
    assert totals["spurious first"] and totals["sites"]
    for exponent in (16,32,64,128,256,512):
        u = 1 << exponent
        v, width = 2*u, 1 << (exponent//2)
        t = 4*v*width
        power = exponent+1+(3-exponent-1)%6
        b = 1 << power
        start = (t*t+12*b-16)//72+b
        assert (t*t+12*b-16)%72 == 0
        period = 1+30*(((1 << (exponent-6))-5)//150)
        assert period % 30 == 1
        z0 = u//7
        offset = ((2-17-72*start)*pow(72*v*v,-1,5))%5
        native_first = exponent.bit_length() % 2 == 0
        plain = run(oracle,u,z0,period,start,17,5,offset,2,native_first)
        planted = run(oracle,u,z0,period,norm(u//3,z0),0,5,0,2,not native_first)
        assert planted["sites"] >= 1
        print(exponent,"ordinary",dict(plain),"planted",dict(planted))


if __name__ == "__main__":
    solver = Oracle()
    try:
        pilot(solver)
    finally:
        solver.release(solver.context)

