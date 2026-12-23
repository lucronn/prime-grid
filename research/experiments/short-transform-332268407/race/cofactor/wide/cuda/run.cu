#include "engine.cu"
#include "verify.hpp"
#include "schedule.hpp"
#include <cstdio>
#include <iostream>
#include <limits>

void success(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}

template<class T> struct Device {
    T* ptr=nullptr;
    size_t capacity;

    explicit Device(size_t n):capacity(n) {
        success(cudaMalloc(reinterpret_cast<void**>(&ptr), n*sizeof(T)));
    }
    Device(const Device&)=delete;
    Device& operator=(const Device&)=delete;
    ~Device() { cudaFree(ptr); }
    void load(const T* source, size_t n) {
        require(n<=capacity,"upload size");
        success(cudaMemcpy(ptr,source,n*sizeof(T),cudaMemcpyHostToDevice));
    }
    void read(T* dest, size_t n) const {
        require(n<=capacity,"read size");
        success(cudaMemcpy(dest,ptr,n*sizeof(T),cudaMemcpyDeviceToHost));
    }
};

struct Scan {
    static constexpr U batch=65536;
    U p, max_m, nstrikes;
    std::vector<U> small;
    Device<Block> work{batch};
    Device<U> counts{batch}, nhits{1};
    Device<W> hits{128};
    Device<Sample> checks{8*width};
    Device<Strike> table;

    Scan(U exponent,U mult,U limit):p(exponent),max_m(mult),small(primes(limit)),
        table(upload_size()) {
        auto rows=strikes(p,max_m,small);
        require(rows.size()==table.capacity,"wrong strike table size");
        table.load(rows.data(),rows.size());
    }

    size_t upload_size() {
        nstrikes=0;
        for (U s:small) {
            U lanes=1;
            while (lanes*s<256) lanes*=2;
            nstrikes+=lanes;
        }
        return size_t(max_m)*nstrikes;
    }

    struct Result { W powers; double time; std::vector<W> found; };
    Result execute(const std::vector<Block>& jobs,bool audit,const char* label) {
        require(!jobs.empty() && (!audit || jobs.size()<=8),"invalid sample");
        std::vector<U> used(batch);
        success(cudaMemset(nhits.ptr,0,sizeof(U)));
        W tested=0,positions=0;
        const auto start=Clock::now();
        for (size_t i=0;i<jobs.size();i+=batch) {
            U n=std::min<size_t>(batch,jobs.size()-i);
            work.load(jobs.data()+i,n);
            screen<<<n,256>>>(work.ptr,table.ptr,nstrikes,p,counts.ptr,hits.ptr,nhits.ptr,
                              audit ? checks.ptr : nullptr);
            success(cudaGetLastError());
            counts.read(used.data(),n);
            for (U j=0;j<n;++j) {
                auto [first,packed]=jobs[i+j];
                U m=packed>>32, length=U(packed);
                require(m && m<=max_m && length<=width && used[j]<=length,"invalid block");
                tested+=used[j];
                positions+=length;
            }
        }
        U count;
        nhits.read(&count,1);
        require(count<=128,"hit overflow");
        std::vector<W> found(count);
        if (count) hits.read(found.data(),count);
        const double time=elapsed(start);
        if (audit) {
            std::vector<Sample> results(jobs.size()*width);
            checks.read(results.data(),results.size());
            for (U i=0;i<jobs.size();++i)
                audit_block(p,jobs[i],used[i],results.data()+i*width,small);
        }
        std::sort(found.begin(),found.end());
        std::cout<<label<<" p="<<p<<" paired=1 blocks="<<jobs.size()
                 <<" positions="<<positions<<" powers="<<tested<<" seconds="<<time<<" hits="<<count;
        for (W k:found) std::cout<<" k="<<k;
        std::cout<<std::endl;
        return {tested,time,found};
    }

    void sample(const std::vector<Block>& jobs) {
        std::vector<Block> subsample;
        for (U i=0;i<8;++i) subsample.push_back(jobs[(jobs.size()-1)*i/7]);
        execute(subsample,true,"sample");
    }
};

void positive(U p,U m,W r,U limit) {
    Scan scan(p,m,limit);
    std::vector<Block> jobs;
    for (U i:{0,31,32,255,256,4175,8191})
        jobs.push_back({r-wheel*i,(W(m)<<32)|(i+1)});
    auto found=scan.execute(jobs,true,"known").found;
    require(found.size()==7 && std::count(found.begin(),found.end(),m*r)==7,"positive control failed");
}

// Every prime power dividing k that lies above B1 for a prime <= B1
// belongs to this pass. Two distinct such prime powers cannot both be
// present because k<B1^2.
U exception_pass(W first,W last) {
    const auto start=Clock::now();
    constexpr U chunk=1<<18;
    std::vector<bool> composite(1600001);
    require(last<1600000ULL*1600000 && last<b1*b1,"bad exception range");
    std::vector<W> values;
    values.reserve(6000000);
    Big total=0;
    for (W s=2;s*s<=last;++s) {
        if (composite[s]) continue;
        for (W i=s*s;i<composite.size();i+=s) composite[i]=true;
        W power=s;
        while (power<=b1) power*=s;
        for (W k=((first-1)/power+1)*power;k<=last;k+=power) {
            values.push_back(k);
            total+=k;
        }
    }
    require(total<=std::numeric_limits<W>::max(),"sum overflow");
    Device<W> keys(chunk);
    Device<Sample> outputs(chunk);
    std::vector<Sample> buffer(chunk);
    U checked=0,found=0;
    for (size_t i=0;i<values.size();i+=chunk) {
        U n=std::min<size_t>(chunk,values.size()-i);
        keys.load(values.data()+i,n);
        exceptions<<<(n+255)/256,256>>>(keys.ptr,n,target,outputs.ptr);
        success(cudaGetLastError());
        outputs.read(buffer.data(),n);
        for (U j=0;j<n;++j) {
            auto [k,lo,hi]=buffer[j];
            require(k==values[i+j] && lo<=UINT32_MAX && (Big(hi)<<32)+lo<Big(2*target)*k+1,
                    "bad exception residue");
            bool hit=lo==1 && hi==0;
            if (hit || j%997==0 || j+1==n) {
                audit_power(target,buffer[j]);
                ++checked;
            }
            if (hit) {
                std::cout<<"factor k="<<k<<std::endl;
                ++found;
            }
        }
    }
    std::cout<<"exceptions count="<<values.size()<<" sum="<<W(total)<<" checked="<<checked
             <<" hits="<<found<<" seconds="<<elapsed(start)<<std::endl;
    return found;
}

constexpr W edge(U i) {
    return (((Big(1)<<70)+(Big(i)<<68))-2)/(2*target)+1;
}

U tune() {
    auto jobs=schedule(target,edge(0),edge(0)+5499999999ULL,true);
    const U max_m=(edge(0)+5499999999ULL)/(b2+1);
    U best=0;
    double fastest=1e9;
    for (auto [limit,expected]:std::array<std::pair<U,W>,4>{{
            {4096,126833746},{8192,108315120},{16384,92582269},{32768,79218016}}}) {
        Scan scan(target,max_m,limit);
        scan.sample(jobs);
        auto result=scan.execute(jobs,false,"timed");
        require(result.powers==expected && result.found.empty(),"M4 cross-check failed");
        std::cout<<"limit "<<limit<<std::endl;
        if (result.time<fastest) {
            fastest=result.time;
            best=limit;
        }
    }
    return best;
}

int main(int argc,char** argv) try {
    require(argc==3,"expected starting slice and exclusive stop");
    const U from=std::stoul(argv[1]), stop=std::stoul(argv[2]);
    require(from<stop && stop<=12,"outside interval");
    std::cout.precision(10);
    const U limit=tune();
    std::cout<<"selected "<<limit<<std::endl;
    for (auto [p,m,r]:controls) positive(U(p),U(m),r,limit);
    Scan scan(target,(edge(stop)-1)/(b2+1),limit);
    for (U i=from;i<stop;++i) {
        const auto start=Clock::now();
        const W first=edge(i), last=edge(i+1)-1;
        std::cout<<"slice "<<i<<std::endl;
        const U hits=exception_pass(first,last);
        std::cout<<"interval first="<<first<<" last="<<last<<std::endl;
        auto jobs=schedule(target,first,last,true);
        scan.sample(jobs);
        auto result=scan.execute(jobs,false,"paired");
        std::cout<<"done "<<i<<" "<<elapsed(start)<<std::endl;
        if (hits || !result.found.empty()) break;
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 1;
}
