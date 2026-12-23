#define main original_complement_entry
#include "pm1_complement.cpp"
#undef main

constexpr W b1 = 11000000;
constexpr W first = ((Big(1)<<69)-2)/(2*target)+1;
constexpr W last = ((Big(1)<<70)-2)/(2*target);
static_assert(last < b1*b1 && first > b2 && 2*Big(target)*last+1 < (Big(1)<<70));

using Residue=std::array<W,2>;
void validate_power(W k, Residue row) {
    auto [a,b] = row;
    mpz_class q = mpz_class((unsigned long)k)*(2*target)+1;
    mpz_class base=2, power;
    mpz_powm_ui(power.get_mpz_t(),base.get_mpz_t(),target,q.get_mpz_t());
    mpz_class value = (mpz_class((unsigned long)b)<<32) + (unsigned long)a;
    require(value < q && value*power%q == 1,"incorrect exception power");
}

// All k divisible by the first s^a>B1 for a prime s<=B1. Each k is
// visited at most once because two different powers have product > B1^2.
void exceptions(Gpu& gpu) {
    auto start=Clock::now();
    std::vector<W> values;
    values.reserve(11000000);
    std::vector<bool> composite(800001);
    static_assert(last < 800000ULL*800000);
    W sum=0;
    for (W s=2; s*s<=last; ++s) {
        if (composite[s]) continue;
        for (W i=s*s; i<composite.size(); i+=s) composite[i]=true;
        W power=s;
        while (power<=b1) power*=s;
        for (W k=((first-1)/power+1)*power;k<=last;k+=power) {
            values.push_back(k);
            sum+=k;
        }
    }
    require(!values.empty(),"no exceptions");
    cl_int err;
    cl_kernel previous=gpu.kernel;
    gpu.kernel=clCreateKernel(gpu.program,"prime_powers",&err);
    success(err);
    constexpr size_t chunk=1<<18;
    auto in=clCreateBuffer(gpu.context,CL_MEM_READ_ONLY,chunk*sizeof(W),nullptr,&err);
    success(err);
    auto out=clCreateBuffer(gpu.context,CL_MEM_WRITE_ONLY,chunk*sizeof(Residue),nullptr,&err);
    success(err);
    gpu.arg(0,in);
    gpu.arg(1,out);
    gpu.arg(2,target);
    gpu.arg(3,W(1)<<11);
    gpu.arg(4,24);
    std::vector<Residue> result(chunk);
    size_t checked=0, hits=0;
    for (size_t i=0; i<values.size(); i+=chunk) {
        size_t n=std::min(chunk,values.size()-i);
        success(clEnqueueWriteBuffer(gpu.queue,in,CL_TRUE,0,n*sizeof(W),values.data()+i,0,nullptr,nullptr));
        success(clEnqueueNDRangeKernel(gpu.queue,gpu.kernel,1,nullptr,&n,nullptr,0,nullptr,nullptr));
        gpu.read(out,n,result.data());
        for (size_t j=0; j<n; ++j) {
            auto [a,b]=result[j];
            W k=values[i+j];
            require((Big(b)<<32)+a < Big(2*target)*k+1,"noncanonical residue");
            bool hit=a==1 && b==0;
            if (j%997==0 || j+1==n || hit) {
                validate_power(k,result[j]);
                ++checked;
            }
            if (hit) {
                std::cout<<"factor k="<<k<<std::endl;
                ++hits;
            }
        }
    }
    clReleaseMemObject(in);
    clReleaseMemObject(out);
    clReleaseKernel(gpu.kernel);
    gpu.kernel=previous;
    std::cout<<"exceptions count="<<values.size()<<" sum="<<sum<<" checked="<<checked
             <<" hits="<<hits<<" seconds="<<std::chrono::duration<double>(Clock::now()-start).count()<<std::endl;
}

// Directly check all powers and each sieve decision across the entire
// range of multipliers. Include the two boundary blocks in every sample.
void audit(Run& run, const std::vector<Block>& work) {
    std::vector<Block> sample;
    for (U i=0; i<Run::audit_size; ++i)
        sample.push_back(work[(work.size()-1)*i/(Run::audit_size-1)]);
    run.execute(sample,true,"sample");
}

int main(int argc, char **argv) try {
    require(argc==3,"expected kernel file and mode");
    const std::string mode=argv[2];
    require(mode=="compare" || mode=="check" || mode=="band","invalid mode");
    Gpu gpu(argv[1]);
    if (mode=="compare") {
        // The original kernel is valid up through 68 bits. Keep identical
        // inputs and sieve decisions to compare it to the new reduction.
        auto jobs=schedule(target,lower,lower+5499999999ULL,true);
        Run run(gpu,target,true,(lower+5499999999ULL)/(b2+1));
        audit(run,jobs);
        for (unsigned i=0;i<4;++i) run.execute(jobs,false,"compare");
        return 0;
    }
    control(gpu,335074093,3,150517510861ULL);
    control(gpu,335074841,4,147680069557ULL);
    control(gpu,335077949,100,4952028247ULL);
    control(gpu,335091863,144,4002829153ULL);
    control(gpu,335097953,124,4095782083ULL);
    control(gpu,335076491,15,104336058527ULL);
    control(gpu,335096347,409,3198020537ULL);
    std::cout<<"interval first="<<first<<" last="<<last<<std::endl;
    exceptions(gpu);
    for (bool paired : {true,false}) {
        if (!paired && mode=="band") break;
        W end = mode=="band" ? last : first+999999999;
        auto jobs=schedule(target,first,end,paired);
        Run run(gpu,target,paired,paired ? end/(b2+1) : 1);
        audit(run,jobs);
        run.execute(jobs,false,paired ? "paired" : "plain");
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 1;
}
