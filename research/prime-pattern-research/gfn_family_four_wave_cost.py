"""Time the 85-bit gate and its share of the complete synthetic screen."""

from decimal import Decimal as D
from pathlib import Path
from random import Random
from struct import pack
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np

import gfn_family_four_wave as wave
from gfn_family_four_gate import WIDTH
from gfn_family_four_gate90 import LOW, HEADER
from gfn_family_square_host import passing
from gfn_discovery_fingerprint_host import configuration, PRIMARY, manifest
from gfn_five_sources import _replace
from gfn_strided_mask import PRIMES


WINDOWS = 356_472_542_425
END = WINDOWS << 22
SEED = 202612239042


def schedule():
    yield -1, LOW, 0
    yield -1, LOW, 1
    starts = Random(SEED).sample(range(LOW,END,WIDTH),32)
    assert LOW not in starts and len(set(starts))==32
    for index, start in enumerate(starts):
        group, rank = divmod(index,16)
        for arm in (0,1,1,0):
            yield group, start, arm ^ group ^ (rank&1)


def prepare(folder):
    data = configuration(0).payload()
    assert manifest(data)==PRIMARY
    for name, text in wave.headers(data).items():
        (folder/name).write_text(text)
    (folder/HEADER.name).write_text(HEADER.read_text())
    fast = _replace(wave.fast_gate(),"namespace four_gate {","namespace fast_gate {")
    (folder/"fast_gate.cuh").write_text(fast)
    source = Path(__file__).with_suffix(".cpp").read_text()
    (folder/"time.cpp").write_text(wave.gate.serial_prefix()+source)
    binary = folder/"timer"
    run(["clang++","-std=c++17","-O3","-Wall","-Wextra","-Werror",
         "time.cpp","-o",binary],cwd=folder,check=True,timeout=30)
    return binary


def count_products(starts):
    # Count scalar work independently of the timer, including failed Euler tests.
    populations = []
    for start in starts:
        live = bytearray([1])*WIDTH
        for p in PRIMES:
            first = (pow(-(1<<24),-1,p)-start)%p
            live[first::p] = bytes(len(range(first,WIDTH,p)))
        assert sum(live)==passing(start,24)[0]
        populations.extend((start+j).bit_count() for j,ok in enumerate(live) if ok)
    # Original gate on k=4t has a conversion, 16 squares, 62 more
    # squares and popcount(t)-1 conditional multiplies. Exclude scale setup.
    fixed = 78*len(populations)
    extra = sum(populations)
    print("Euler calls, minimum and maximum popcount, canonical moves, R90 moves, saved %",
          len(populations),min(populations),max(populations),fixed+extra,fixed,
          100*extra/(fixed+extra))


def compare(binary, plan):
    order = list(schedule())
    payload = plan+b"".join(pack("<QI",start,arm) for _,start,arm in order)
    result = run([binary],input=payload,cwd=binary.parent,check=True,stdout=PIPE,timeout=45)
    lines = iter(result.stdout.decode().splitlines())
    setup = next(lines).split()
    assert setup[0]=="Setup"
    print("One-time plan read and mask generation CPU and wall",*setup[1:])
    records = {}
    times = np.zeros((2,2,4))
    for (group,start,arm),line in zip(order,lines,strict=True):
        row = line.split()
        assert list(map(int,row[:2]))==[start,arm]
        masked,used,checks,hits = map(int,row[2:6])
        expected, positions = passing(start,24)
        assert masked==expected and used==len(positions) and list(map(int,row[10:]))==positions
        assert hits==0
        item = masked,used,checks
        assert records.setdefault(start,item)==item
        cpu,wall,total,elapsed = map(float,row[6:10])
        assert total>cpu>0 and elapsed>wall>0
        if group>=0:
            times[group,arm] += cpu,wall,total,elapsed
    del records[LOW]
    assert len(records)==32
    print("Distinct windows, masked, passes, exact probes",len(records),*np.sum(list(records.values()),axis=0))
    count_products(records)
    for i,label in enumerate(("gate CPU","gate wall","complete CPU","complete wall")):
        a,b = times[:,:,i].T
        print(label,"baseline s, R90 s, savings % by group",a,b,100*(1-b/a),
              "pooled %",100*(1-b.sum()/a.sum()))
        print("Both groups improved",bool((b<a).all()))


def limit():
    assert LOW == 1<<60 and LOW % (1<<22)==0
    count = WINDOWS-(LOW>>22)
    charge = D("0.1099594984375")*D("1.1880153")
    years = count*charge/D(31_557_600)
    print("Affected windows, total share %, cost at width stress, fraction of reference %",
          count,100*count/WINDOWS,years,100*years/D("93490.705158"))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        binary = prepare(folder)
        start = process_time()
        plan,_,_ = wave.graph.build(folder)
        print("One-time plan construction and checks CPU",process_time()-start)
        compare(binary,plan)
        limit()
