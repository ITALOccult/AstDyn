#include <astdyn/io/SPKReader.hpp>
#include <iostream>
#include <iomanip>
#include <vector>

#include "bsp_info_format.hpp"

namespace {

using namespace bsp_info;

void print_table_header(const char* path, std::size_t segment_count) {
    std::cout << "\n=== BSP Information Report ===\n";
    std::cout << "File: " << path << "\n";
    std::cout << "Number of segments: " << segment_count << "\n\n";

    std::cout << std::left << std::setw(BODY_WIDTH) << "Body ID"
              << std::setw(CENTER_WIDTH) << "Center ID"
              << std::setw(FRAME_WIDTH) << "Frame" << std::setw(TYPE_WIDTH)
              << "Type" << "Range (ET s from J2000)\n";
    std::cout << std::string(RULE_LENGTH, '-') << "\n";
}

template <typename Segment>
void print_segment(const Segment& s) {
    std::cout << std::left << std::setw(BODY_WIDTH) << s.body_id
              << std::setw(CENTER_WIDTH) << s.center_id
              << std::setw(FRAME_WIDTH) << s.frame_id << std::setw(TYPE_WIDTH)
              << s.type << std::fixed << std::setprecision(1) << s.start_et
              << " to " << s.end_et << "\n";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cout << "Usage: bsp_info <file.bsp>\n";
        return 1;
    }
    try {
        astdyn::io::SPKReader spk(argv[1]);
        auto segments = spk.getSegments();
        print_table_header(argv[1], segments.size());
        for (const auto& s : segments) print_segment(s);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
    }
    return 0;
}
