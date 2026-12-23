#include <cuda_runtime.h>
#include "sieve.hpp"
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

using Clock = std::chrono::steady_clock;
constexpr U threads=256;
constexpr U chunk=1<<19;

void checked(cudaError_t status) {
    if (status!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}
void require(bool ok,const char* why) {
    if (!ok) throw std::runtime_error(why);
}

template<class T>
T* device(U count) {
    T* p;
    checked(cudaMalloc(&p,sizeof(T)*count));
    return p;
}

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}

__global__ void initial(const U* primes,U n,U* a,U* b) {
    U idx=blockIdx.x*blockDim.x+threadIdx.x;
    if (idx>=n*rows) return;
    U q=primes[idx/rows], row=idx%rows;
    small(q,row,false,a);
    small(q,row,true,b);
}

template<int mode>
__global__ void process(const U* primes,U n,U h,U* a) {
    U idx=blockIdx.x*blockDim.x+threadIdx.x;
    if (idx>=n) return;
    U q=primes[idx];
    if (mode==0) single(q,a);
    if (mode==1) blocks(q,h,a);
    if (mode==2) words(q,h,a);
}

__global__ void compare(const U* a,const U* b,U* error) {
    U idx=blockIdx.x*blockDim.x+threadIdx.x;
    if (a[idx]!=b[idx]) atomicAdd(error,1u);
}

__global__ void audit(const U* a,const U* b,U* bitmap,U* error) {
    U i=blockIdx.x*blockDim.x+threadIdx.x;
    U q=a[i];
    bool valid=(q==b[i]);
    if (valid && q!=no_factor) {
        // Check every stored witness using positive powers from the actual signed base.
        U n=first+i/width;
        int u=int(2*(i%width)+1)-int(width);
        W r=u<0 ? q-U(-u)%q : U(u)%q;
        W power=2;
        while (n) {
            if (n&1) r=r*power%q;
            power=power*power%q;
            n>>=1;
        }
        valid=(q>2 && (q&1) && r==q-1);
    }
    if (!valid) atomicAdd(error,1u);
    U word=__ballot_sync(0xffffffffu,q==no_factor);
    if (threadIdx.x%32==0) bitmap[i/32]=word;
}

void finish() {
    checked(cudaGetLastError());
    checked(cudaDeviceSynchronize());
}

struct Engine {
    U *p=device<U>(chunk), *a=device<U>(total), *b=device<U>(total);
    U *bits=device<U>(total/32), *error=device<U>(1);
    std::vector<U> primes;
    U tested=0;
    double search=0, replay=0, setup=0;

    Engine() {
        primes.reserve(chunk);
        checked(cudaMemset(a,255,total*sizeof(U)));
        checked(cudaMemset(b,255,total*sizeof(U)));
        checked(cudaMemset(error,0,sizeof(U)));
    }

    void verify() {
        U errors;
        checked(cudaMemcpy(&errors,error,sizeof(U),cudaMemcpyDeviceToHost));
        require(errors==0,"witness or coverage mismatch");
    }

    void benchmark(U h) {
        constexpr U count=1<<18;
        require(primes.size()>=count,"short benchmark");
        U* reference=device<U>(total);
        U* temp=device<U>(total);
        // Warm all three variants. Reset output outside the timed regions.
        bool first_run=true;
        for (int mode : {0,1,2,0,1,2,2,1,0}) {
            U* output=first_run ? reference : temp;
            checked(cudaMemset(output,255,total*sizeof(U)));
            finish();
            auto start=Clock::now();
            if (mode==0) process<0><<<count/threads,threads>>>(p,count,h,output);
            if (mode==1) process<1><<<count/threads,threads>>>(p,count,h,output);
            if (mode==2) process<2><<<count/threads,threads>>>(p,count,h,output);
            finish();
            double seconds=elapsed(start);
            if (!first_run) {
                compare<<<total/threads,threads>>>(reference,temp,error);
                finish();
                verify();
            }
            first_run=false;
            std::printf("bench %u %u %u %u %d %.9f\n",h,count,primes[0],primes[count-1],mode,seconds);
        }
        checked(cudaFree(reference));
        checked(cudaFree(temp));
    }

    void submit(U h,bool bench) {
        U count=primes.size();
        require(count>0 && count<=chunk,"bad prime batch");
        tested+=count;
        checked(cudaMemcpy(p,primes.data(),count*sizeof(U),cudaMemcpyHostToDevice));
        if (bench) benchmark(h);
        auto start=Clock::now();
        if (!h) {
            initial<<<(rows*count+threads-1)/threads,threads>>>(p,count,a,b);
            finish();
            setup+=elapsed(start);
        } else {
            U grid=(count+threads-1)/threads;
            process<2><<<grid,threads>>>(p,count,h,a);
            finish();
            search+=elapsed(start);
            start=Clock::now();
            process<1><<<grid,threads>>>(p,count,h,b);
            finish();
            replay+=elapsed(start);
        }
        primes.clear();
    }

    void save(U depth) {
        audit<<<total/threads,threads>>>(a,b,bits,error);
        finish();
        verify();
        std::vector<U> bitmap(total/32), first_row(width);
        checked(cudaMemcpy(bitmap.data(),bits,total/8,cudaMemcpyDeviceToHost));
        checked(cudaMemcpy(first_row.data(),a,width*sizeof(U),cudaMemcpyDeviceToHost));
        U left=0;
        for (U w:bitmap) left+=__builtin_popcount(w);
        std::string tag=std::to_string(depth);
        std::ofstream out("bits"+tag,std::ios::binary);
        out.write((char*)bitmap.data(),total/8);
        std::ofstream row("row"+tag,std::ios::binary);
        row.write((char*)first_row.data(),width*sizeof(U));
        require(bool(out) && bool(row),"unable to save verified batch");
        std::printf("audit %u %u %u %u\n",depth,left,total-left,tested);
        std::fflush(stdout);
    }
};

int main() try {
    auto start=Clock::now();
    Engine engine;
    std::vector<U> small_primes;
    for (U p=3; p*p<(1u<<31); p+=2) {
        bool prime=true;
        for (U d=3; d*d<=p; d+=2)
            if (p%d==0) { prime=false; break; }
        if (prime) small_primes.push_back(p);
    }
    for (U q:small_primes) if (q<2*width) engine.primes.push_back(q);
    engine.submit(0,false);
    // pi(2^d), d=14..31, including 2.
    const U counts[]={1900,3512,6542,12251,23000,43390,82025,155611,295947,564163,
                      1077871,2063689,3957809,7603553,14630843,28192750,54400028,105097565};
    require(engine.tested+1==counts[0],"small prime count");
    std::printf("start %u %u %u %u %.9f\n",first,width,rows,engine.tested,engine.setup);
    std::vector<unsigned char> composite(1<<19);
    for (U depth=15; depth<=31; ++depth) {
        U end=1u<<depth;
        bool bench=depth==26 || depth==31;
        auto began=Clock::now();
        double word_time=engine.search, block_time=engine.replay;
        for (U left=end/2; left<end;) {
            U right=std::min(left+(1u<<20),end);
            U slots=(right-left)/2;
            std::fill_n(composite.begin(),slots,0);
            for (U p:small_primes) {
                if (p*p>=right) break;
                U x=std::max(p*p,((left+p-1)/p)*p);
                if (!(x&1)) x+=p;
                for (U j=(x-left)/2; j<slots; j+=p) composite[j]=1;
            }
            for (U j=0; j<slots; ++j) if (!composite[j]) {
                engine.primes.push_back(left+2*j+1);
                if (engine.primes.size()==chunk) {
                    engine.submit(depth-14,bench);
                    bench=false;
                }
            }
            left=right;
        }
        if (!engine.primes.empty()) engine.submit(depth-14,bench);
        require(engine.tested+1==counts[depth-14],"cumulative prime count");
        std::printf("done %u %u %.9f %.9f %.9f\n",depth,engine.tested,
                    engine.search-word_time,engine.replay-block_time,elapsed(began));
        std::fflush(stdout);
        if (depth==26 || depth==31) engine.save(depth);
    }
    std::printf("total %.9f %.9f %.9f\n",engine.search,engine.replay,elapsed(start));
} catch(const std::exception& e) {
    std::fprintf(stderr,"%s\n",e.what());
    return 1;
}
