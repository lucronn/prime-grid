// Host-only, read-only snapshots of the device executing the timed work.
struct nvmlDevice_st;

class GpuSensor {
    using Device = nvmlDevice_st*;
    using Query = int (*)(Device, unsigned, unsigned*);
    using Status = int (*)();
    using Lookup = int (*)(const char*, Device*);

    void* library;
    Device device = nullptr;
    Query clock;
    Query temperature;
    Status shutdown;

    template<class Function>
    Function load(const char* name) {
        auto pointer = dlsym(library,name);
        require(pointer!=nullptr,name);
        return reinterpret_cast<Function>(pointer);
    }

public:
    GpuSensor() : library(dlopen("libnvidia-ml.so.1",RTLD_NOW | RTLD_LOCAL)) {
        require(library!=nullptr,"NVML unavailable");
        const auto init = load<Status>("nvmlInit_v2");
        const auto lookup = load<Lookup>("nvmlDeviceGetHandleByPciBusId_v2");
        clock = load<Query>("nvmlDeviceGetClockInfo");
        temperature = load<Query>("nvmlDeviceGetTemperature");
        shutdown = load<Status>("nvmlShutdown");
        int ordinal = 0;
        char pci[32] = {};
        check(cudaGetDevice(&ordinal));
        check(cudaDeviceGetPCIBusId(pci,sizeof(pci),ordinal));
        require(init()==0 && lookup(pci,&device)==0 && device,"NVML device lookup");
    }

    GpuSensor(const GpuSensor&) = delete;
    GpuSensor& operator=(const GpuSensor&) = delete;

    void sample(int round, int phase) const {
        unsigned mhz = 0, celsius = 0;
        // NVML_CLOCK_SM = 1 and NVML_TEMPERATURE_GPU = 0.
        require(clock(device,1,&mhz)==0 && temperature(device,0,&celsius)==0,"NVML reading");
        std::printf("SENSOR %d %d %u %u\n",round,phase,mhz,celsius);
    }

    ~GpuSensor() {
        shutdown();
        dlclose(library);
    }
};
