"""Assemble the old paired sieve with interchangeable reduction kernels."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

here=Path(__file__).resolve().parent
prior=here.parent/"cuda"
sys.path.insert(0,str(prior))
import controller, prepare
from prepare import change, m, require

def bundle():
    files=controller.bundle()
    previous=json.loads((prior/"result.json").read_bytes())
    require(controller.hashes(files)==previous["sources"],"previous CUDA files differ")
    files["mersenne_tf28.cuh"]=(m.project/"mersenne_tf28.cuh").read_text()
    engine=files["engine.cu"].split("__global__ void exceptions(")[0]
    engine='#include "mersenne_tf28.cuh"\n'+engine
    engine=change(engine,"__global__ void screen(","template<bool Packed>\n__global__ void screen(")
    files["engine.cu"]=change(engine,"value = residue(p, k);",
        "value = Packed ? inverse_power28(p,k) : residue(p,k);")
    run=files["run.cu"].split("// Every prime power")[0]
    run=change(run,"struct Scan {","struct Scan {\n    bool packed=true;")
    start=run.index("            screen<<<")
    end=run.index(";",start)+1
    call=run[start:end].strip()
    run=run[:start]+"            if (packed) "+call.replace("screen<<<","screen<true><<<")+"\n"+(
        "            else "+call.replace("screen<<<","screen<false><<<"))+run[end:]
    files["run.cu"]=run+(here/"experiment.cu").read_text()
    files["remote.py"]=change(files["remote.py"],'["./run","0","12"]','["./run","0","16"]')
    return files

host_test=r'''
#include <random>
int main() {
    std::mt19937_64 rng(73);
    U total=0, matches=0;
    auto test=[&](U p,W k) {
        auto a=inverse_power28(p,k);
        auto b=residue(p,k);
        require(a.x==b.x && a.y==b.y,"reduction disagreement");
        audit_power(p,{k,a.x,a.y});
        ++total;
        if (a.x==1 && !a.y) ++matches;
    };
    for (auto [p,m,r]:controls) test(p,m*r);
    require(matches==8,"known factor missing");
    for (int size=67;size<78;++size) {
        for (U i=0;i<5000;++i) {
            U p=i%2 ? target : (rng()%((1u<<30)-84-(1u<<28))+(1u<<28))|1;
            W lo=((Big(1)<<size)-2)/(2*p)+1;
            W last=((Big(1)<<(size+1))-2)/(2*p);
            test(p,i<3 ? lo : (i<6 ? last : lo+rng()%(last-lo+1)));
        }
    }
    for (U i=0;i<16;++i) {
        for (U j=0;j<=1024;++j) test(target,edge(i)+(edge(i+1)-edge(i)-1)*j/1024);
    }
    std::cout<<total<<" "<<matches<<" "<<edge(0)<<" "<<edge(16)-1<<std::endl;
}
'''

def check(files):
    with tempfile.TemporaryDirectory(dir=here) as td:
        work=Path(td)
        for key,value in files.items():
            (work/key).write_text(value)
        (work/"cuda_runtime.h").write_text(prepare.stub)
        program=change(re.sub("<<<.*?>>>","",files["run.cu"]),"int main(int argc","int cuda_main(int argc")
        (work/"check.cpp").write_text(program+host_test)
        subprocess.run(["clang++","-O2","-std=c++17","-fsanitize=undefined","-fno-sanitize-recover=all",
                        "-I.","check.cpp","-o","check"],cwd=work,timeout=20,check=True)
        out=subprocess.check_output(["./check"],cwd=work,text=True,timeout=8)
    n,hits,first,last=map(int,out.split())
    require(n==71408 and hits>=8 and (first,last)==m.controls.interval(1<<72,1<<73),"missing controls")
    return dict(sources=controller.hashes(files), comparisons=n, matches=hits, first=first,last=last)

if __name__=="__main__":
    value=check(bundle())
    if sys.argv[1:]==["--record"]:
        with (here/"checked.json").open("x") as f:
            json.dump(value,f,indent=2)
    require(value==json.loads((here/"checked.json").read_bytes()),"changed preflight")
    print(value)
