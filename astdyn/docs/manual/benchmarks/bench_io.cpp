// Reading times quoted in the Performance chapter: .rwo parser and SPK.
// Usage: bench_io <203.rwo> <de440s.bsp>
#include <astdyn/AstDyn.hpp>
#include <astdyn/observations/RWOReader.hpp>
#include <astdyn/ephemeris/DE441Provider.hpp>
#include <chrono>
#include <cstdio>
using namespace astdyn;
template<class F> double ms(F f){auto a=std::chrono::steady_clock::now();f();return std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-a).count();}
int main(int, char** argv){
  for(int k=0;k<4;++k){ size_t n=0; double t=ms([&]{n=observations::RWOReader::readFile(argv[1]).size();}); std::printf("rwo %zu obs %.2f ms\n",n,t);}
  for(int k=0;k<4;++k){ std::unique_ptr<ephemeris::DE441Provider> p; double t=ms([&]{p=std::make_unique<ephemeris::DE441Provider>(argv[2]);});
    double q=ms([&]{ (void)p->getPosition(ephemeris::CelestialBody::EARTH, time::EpochTDB::from_mjd(61000.0));});
    double q2=ms([&]{ for(int i=0;i<1000;++i) (void)p->getPosition(ephemeris::CelestialBody::EARTH, time::EpochTDB::from_mjd(61000.0+i*0.37));});
    std::printf("open %.3f ms first %.4f ms 1000 queries %.3f ms\n",t,q,q2);}
}
