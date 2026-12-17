#include <astdyn/observations/MPCReader.hpp>
#include <iostream>
#include <iomanip>
#include <map>

using namespace astdyn;

int main(int argc, char* argv[]) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <observations.txt>\n";
        return 1;
    }
    
    // Parse MPC observations
    std::string filename = argv[1];
    auto observations = observations::MPCReader::readFile(filename);
    if (observations.empty()) {
        std::cerr << "No observations parsed\n";
        return 1;
    }
    
    std::cout << "Loaded " << observations.size() << " observations\n";
    std::cout << "Time span: " << std::fixed << std::setprecision(1)
              << (observations.back().time.mjd() - observations.front().time.mjd())
              << " days\n\n";
    
    // Display first 5 observations
    std::cout << "First 5 observations:\n";
    std::cout << "Epoch (MJD UTC)  RA (deg)      Dec (deg)     Obs Code\n";
    
    for (size_t i = 0; i < std::min<size_t>(5, observations.size()); ++i) {
        const auto& obs = observations[i];
        std::cout << std::setw(14) << std::setprecision(5) << obs.time.mjd() << "  "
                  << std::setw(12) << std::setprecision(6) << obs.ra.to_deg() << "  "
                  << std::setw(12) << obs.dec.to_deg() << "  "
                  << obs.observatory_code << "\n";
    }
    
    // Count observations by observatory
    std::map<std::string, int> obs_counts;
    for (const auto& obs : observations) {
        obs_counts[obs.observatory_code]++;
    }
    
    std::cout << "\nObservations by observatory:\n";
    for (const auto& [code, count] : obs_counts) {
        std::cout << "  " << code << ": " << count << "\n";
    }
    
    return 0;
}
