// A paired sieve for the part of the 68-bit trial interval that survives
// ordinary P-1 screening. See pm1_complement.cl for the GPU arithmetic.
#define CL_SILENCE_DEPRECATION
#include <OpenCL/opencl.h>
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using U = uint32_t;
using W = uint64_t;
using Big = __uint128_t;
using Clock = std::chrono::steady_clock;
constexpr U wheel=4620, width=8192, batch=4096, sieve_limit=4096;
constexpr W b2=2800010640;
constexpr U target=1000000007;
constexpr W lower=((Big(1)<<67)-2)/(2*target)+1;
constexpr W upper=((Big(1)<<68)-2)/(2*target);
struct Block { W start, packed; };
using Strike = std::array<U,4>;
using Check = std::array<W,4>;

void require(bool ok, const std::string& reason) {
    if (!ok) throw std::runtime_error(reason);
}

void success(cl_int error) {
    require(error==CL_SUCCESS,"OpenCL error "+std::to_string(error));
}

std::vector<U> primes() {
    std::vector<U> result;
    for (U s=3; s<sieve_limit; s+=2) {
        U i=3;
        while (i*i<=s && s%i) i+=2;
        if (i*i>s && wheel%s) result.push_back(s);
    }
    return result;
}

U inverse(U a, U s) {
    U v=1;
    for (U power=s-2; power; power>>=1) {
        if (power&1) v=v*a%s;
        a=a*a%s;
    }
    return v;
}

std::vector<Strike> strikes(U p, U max_m, bool paired) {
    std::vector<Strike> table;
    for (U m=1; m<=max_m; ++m) {
        for (U s:primes()) {
            U stride=2*W(p)*m%s;
            U qroot=stride ? s-inverse(stride,s) : UINT32_MAX;
            U lanes=1;
            while (lanes*s<256) lanes*=2;
            for (U i=0; i<lanes; ++i) {
                Strike row={s|(inverse(wheel%s,s)<<16),UINT32_MAX/s,qroot,(lanes<<16)|i};
                table.push_back(row);
                if (paired) {
                    row[2]=0;
                    table.push_back(row);
                }
            }
        }
    }
    return table;
}

bool admissible(U p, U m, W r, bool paired) {
    U q=(2*W(p)*m%wheel)*(r%wheel)%wheel+1;
    U mod8=(2*p*m*U(r)+1)&7;
    return (mod8==1 || mod8==7) && std::gcd(q,wheel)==1 &&
           (!paired || std::gcd(U(r%wheel),wheel)==1);
}

// Group r by its class modulo the wheel. Multipliers m for which 2pmr+1
// is never 1 or 7 mod 8 drop out naturally.
std::vector<Block> schedule(U p, W first, W last, bool paired) {
    std::vector<Block> blocks;
    U max_m=paired ? last/(b2+1) : 1;
    for (U m=1; m<=max_m; ++m) {
        W low=paired ? std::max(b2+1,(first+m-1)/m) : first;
        W high=last/m;
        for (W r=low; r<=high && r<low+wheel; ++r) {
            if (!admissible(p,m,r,paired)) continue;
            for (W start=r; start<=high; start+=width*wheel) {
                W length=std::min<W>(width, (high-start)/wheel+1);
                blocks.push_back({start,(W(m)<<32)|length});
            }
        }
    }
    return blocks;
}

void audit_block(U p, bool paired, Block b, U count, const Check *values) {
    U m=b.packed>>32;
    U size=U(b.packed);
    std::vector<unsigned char> seen(size,0);
    mpz_class base=2, result, q;
    for (U j=0; j<count; ++j) {
        auto [k,lo,hi,unused]=values[j];
        W i=(k/m-b.start)/wheel;
        require(i<size && !seen[i] && k==m*(b.start+i*wheel),"bad offset");
        seen[i]=1;
        q=mpz_class((unsigned long)k)*(2*p)+1;
        mpz_powm_ui(result.get_mpz_t(),base.get_mpz_t(),p,q.get_mpz_t());
        mpz_class value=(mpz_class((unsigned long)hi)<<32)+(unsigned long)lo;
        require(value<q && (result*value)%q==1,"incorrect GPU residue at k="+std::to_string(k));
    }
    auto small=primes();
    for (U j=0; j<size; ++j) {
        W r=b.start+wheel*j;
        Big factor=Big(2*p)*m*r+1;
        bool keep=admissible(p,m,r,paired);
        for (U s:small) {
            if (factor%s==0 || (paired && r%s==0)) {
                keep=false;
                break;
            }
        }
        require(keep==bool(seen[j]),"sieve disagreement");
    }
}

struct Gpu {
    cl_context context;
    cl_command_queue queue;
    cl_program program;
    cl_kernel kernel;

    explicit Gpu(const char *file) {
        cl_device_id gpu;
        success(clGetDeviceIDs(nullptr,CL_DEVICE_TYPE_GPU,1,&gpu,nullptr));
        cl_int err;
        context=clCreateContext(nullptr,1,&gpu,nullptr,nullptr,&err);
        success(err);
        queue=clCreateCommandQueue(context,gpu,0,&err);
        success(err);
        std::ifstream input(file);
        std::string code((std::istreambuf_iterator<char>(input)),{});
        require(!code.empty(),"missing kernel");
        const char *source=code.c_str();
        program=clCreateProgramWithSource(context,1,&source,nullptr,&err);
        success(err);
        if (clBuildProgram(program,1,&gpu,"",nullptr,nullptr)!=CL_SUCCESS) {
            char log[8192]={};
            clGetProgramBuildInfo(program,gpu,CL_PROGRAM_BUILD_LOG,sizeof(log)-1,log,nullptr);
            throw std::runtime_error(log);
        }
        kernel=clCreateKernel(program,"screen",&err);
        success(err);
        size_t group;
        success(clGetKernelWorkGroupInfo(kernel,gpu,CL_KERNEL_WORK_GROUP_SIZE,sizeof(group),&group,nullptr));
        require(group>=256,"insufficient group size");
    }

    ~Gpu() {
        clReleaseKernel(kernel);
        clReleaseProgram(program);
        clReleaseCommandQueue(queue);
        clReleaseContext(context);
    }

    template<class T> void arg(U index, T value) {
        success(clSetKernelArg(kernel,index,sizeof(value),&value));
    }

    template<class T> void read(cl_mem mem, size_t count, T *out) {
        success(clEnqueueReadBuffer(queue,mem,CL_TRUE,0,count*sizeof(T),out,0,nullptr,nullptr));
    }
};

struct Run {
    Gpu& gpu;
    U p;
    bool paired;
    U max_m;
    cl_mem blocks, results, hits, nhits, audit, table;
    static constexpr U audit_size=8;

    cl_mem buffer(size_t size, void *initial=nullptr) {
        cl_int err;
        auto mem=clCreateBuffer(gpu.context,initial ? CL_MEM_COPY_HOST_PTR : CL_MEM_READ_WRITE,
                                size,initial,&err);
        success(err);
        return mem;
    }

    Run(Gpu &device,U exponent,bool pair,U multipliers) :
        gpu(device),p(exponent),paired(pair),max_m(multipliers) {
        auto entries=strikes(p,max_m,paired);
        U n=entries.size()/max_m;
        U bits=0;
        while (((p+70)>>bits)>70) ++bits;
        W initial=W(1)<<(70-((p+70)>>bits));
        blocks=buffer(batch*sizeof(Block));
        results=buffer(batch*sizeof(Strike));
        hits=buffer(128*sizeof(W));
        nhits=buffer(sizeof(U));
        audit=buffer(audit_size*width*sizeof(Check));
        table=buffer(entries.size()*sizeof(Strike),entries.data());
        gpu.arg(0,blocks);
        gpu.arg(1,table);
        gpu.arg(2,n);
        gpu.arg(3,p);
        gpu.arg(4,initial);
        gpu.arg(5,bits);
        gpu.arg(6,results);
        gpu.arg(7,hits);
        gpu.arg(8,nhits);
        gpu.arg(9,audit);
    }

    ~Run() {
        for (cl_mem mem:{blocks,results,hits,nhits,audit,table}) clReleaseMemObject(mem);
    }

    std::vector<W> execute(const std::vector<Block>& jobs, bool check, const char *name) {
        require(!jobs.empty() && (!check || jobs.size()<=audit_size),"bad batch length");
        U count=0;
        success(clEnqueueWriteBuffer(gpu.queue,nhits,CL_TRUE,0,sizeof(count),&count,0,nullptr,nullptr));
        gpu.arg(10,U(check));
        W tested=0, positions=0;
        auto start=Clock::now();
        std::vector<Strike> summaries(batch);
        for (size_t i=0; i<jobs.size(); i+=batch) {
            size_t n=std::min<size_t>(batch,jobs.size()-i);
            success(clEnqueueWriteBuffer(gpu.queue,blocks,CL_TRUE,0,n*sizeof(Block),jobs.data()+i,
                                         0,nullptr,nullptr));
            size_t global=n*256, local=256;
            success(clEnqueueNDRangeKernel(gpu.queue,gpu.kernel,1,nullptr,&global,&local,0,nullptr,nullptr));
            gpu.read(results,n,summaries.data());
            for (U j=0; j<n; ++j) {
                auto [used,length,m,unused]=summaries[j];
                require(used<=length && m<=max_m && m && (W(m)<<32 | length)==jobs[i+j].packed,
                        "invalid GPU summary");
                tested+=used;
                positions+=length;
            }
        }
        gpu.read(nhits,1,&count);
        require(count<=128,"factor buffer overflow");
        std::vector<W> found(count);
        if (count) gpu.read(hits,count,found.data());
        double seconds=std::chrono::duration<double>(Clock::now()-start).count();
        if (check) {
            std::vector<Check> data(jobs.size()*width);
            gpu.read(audit,data.size(),data.data());
            for (U j=0; j<jobs.size(); ++j)
                audit_block(p,paired,jobs[j],summaries[j][0],data.data()+j*width);
        }
        std::cout<<name<<" p="<<p<<" paired="<<paired<<" blocks="<<jobs.size()
                 <<" positions="<<positions<<" powers="<<tested<<" seconds="<<seconds
                 <<" hits="<<count;
        for (W k:found) std::cout<<" k="<<k;
        std::cout<<std::endl;
        return found;
    }
};

void control(Gpu& gpu,U p,U m,W r) {
    Run run(gpu,p,true,m);
    require(admissible(p,m,r,true),"bad control class");
    std::vector<Block> cases;
    for (U i:{0,31,32,255,256,4175,8191})
        cases.push_back({r-wheel*i,(W(m)<<32)|(i+1)});
    auto hits=run.execute(cases,true,"known");
    require(hits.size()==cases.size() && std::count(hits.begin(),hits.end(),m*r)==long(cases.size()),
            "missed known divisor");
}

int main(int argc, char **argv) try {
    require(argc==3,"expected kernel path and mode (check, compare, band or plain)");
    std::string mode=argv[2];
    require(mode=="check" || mode=="compare" || mode=="band" || mode=="plain","unknown mode");
    Gpu gpu(argv[1]);
    control(gpu,335067541,20,19424279821);
    control(gpu,335076331,20,20137576609);
    control(gpu,335077201,24,14853037289);
    control(gpu,335094637,16,16636194647);
    W last=(mode=="band" || mode=="plain") ? upper : lower+999999999;
    std::cout<<"interval first="<<lower<<" last="<<last<<std::endl;
    for (bool paired:{true,false}) {
        if ((mode=="band" && !paired) || (mode=="plain" && paired)) continue;
        auto start=Clock::now();
        auto jobs=schedule(target,lower,last,paired);
        Run run(gpu,target,paired,paired ? last/(b2+1) : 1);
        std::vector<Block> sample;
        for (U i=0; i<Run::audit_size; ++i)
            sample.push_back(jobs[(jobs.size()-1)*i/(Run::audit_size-1)]);
        run.execute(sample,true,"sample");
        if (mode!="check") {
            run.execute(jobs,false,mode.c_str());
            std::cout<<"with_plan_and_sample="<<std::chrono::duration<double>(Clock::now()-start).count()
                     <<std::endl;
        }
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 1;
}
