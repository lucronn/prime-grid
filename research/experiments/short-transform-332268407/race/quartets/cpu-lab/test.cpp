#include "../../../../../eff-prime-search/quartet_validate.cpp"
#include <chrono>
#include <cassert>
#include <vector>

using Clock = std::chrono::steady_clock;
double now() { return std::chrono::duration<double>(Clock::now().time_since_epoch()).count(); }
int main() {
  std::vector<uint32_t> a(6*length), b(6*length);
  constexpr Word h=134217727;
  for (int i=0;i<6;i++) {
    const Word p=primes[i], x=(h*h % p)*3 % p;
    for (Word j=0;j<length;j++) {
      a[i*length+j]=h;
      b[i*length+j]=x*(2*j+2+p-length) % p;
    }
  }
  double t=now();
  bool ok=verify_result(a.data(),b.data(),3);
  std::printf("full expected=1 got=%d duration=%.4f\n",int(ok),now()-t);
  assert(ok);
}
