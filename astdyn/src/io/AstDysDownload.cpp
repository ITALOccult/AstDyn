/**
 * @file AstDysDownload.cpp
 * @brief Download of the AstDyS elements and observations of a numbered
 *        asteroid.
 */

#include "AstDysDownload.hpp"

#include <curl/curl.h>

#include <algorithm>
#include <astdyn/io/NetworkPolicy.hpp>
#include <cctype>
#include <cstdio>
#include <iostream>
#include <stdexcept>

#include "AstDysConstants.hpp"
#include "HttpTransfer.hpp"

namespace astdyn::io::astdys {
namespace {

/// One AstDyS file: where it is and where it goes.
struct RemoteFile {
    std::string url;
    std::string path;
};

size_t write_data(void* data, size_t size, size_t count, FILE* stream) {
    return fwrite(data, size, count, stream);
}

bool transfer(CURL* curl, const RemoteFile& file, FILE* output) {
    curl_easy_setopt(curl, CURLOPT_URL, file.url.c_str());
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, write_data);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, output);
    curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
    return is_transferred(curl, "AstDyS");
}

bool download_file(const RemoteFile& file) {
    require_network_access("AstDyS (" + file.url + ")");
    CURL* curl = curl_easy_init();
    if (!curl) return false;
    FILE* output = fopen(file.path.c_str(), "wb");
    if (!output) {
        curl_easy_cleanup(curl);
        return false;
    }
    const bool is_downloaded = transfer(curl, file, output);
    fclose(output);
    curl_easy_cleanup(curl);
    return is_downloaded;
}

std::string number_of(const std::string& object_name) {
    std::string number = object_name;
    number.erase(std::remove_if(number.begin(), number.end(),
                                [](char c) { return !std::isdigit(c); }),
                 number.end());
    if (number.empty()) {
        throw std::runtime_error(
            "fit_from_astdys: Cannot parse object number from '" + object_name +
            "'");
    }
    return number;
}

RemoteFile remote_file(const std::string& base_url, const std::string& number,
                       const std::string& local_stem,
                       const std::string& extension) {
    // AstDyS groups numbered asteroids in folders named by the first digit.
    const std::string name = number + extension;
    return {base_url + number.substr(0, 1) + "/" + name,
            local_stem + extension};
}

void fetch(const RemoteFile& file, const std::string& what) {
    if (!download_file(file))
        throw std::runtime_error("Failed to download " + what +
                                 " from: " + file.url);
}

}  // namespace

DownloadedFiles download_numbered(const std::string& object_name,
                                  const std::string& download_dir) {
    const std::string number = number_of(object_name);
    const std::string stem = download_dir + "/" + number;
    const auto elements = remote_file(ELEMENTS_URL, number, stem, ".oel");
    const auto observations =
        remote_file(OBSERVATIONS_URL, number, stem, ".rwo");
    std::cout << "\n=== Downloading from AstDyS ===\n";
    std::cout << "Object: " << object_name << " (" << number << ")\n";
    fetch(elements, "elements");
    fetch(observations, "observations");
    return {elements.path, observations.path};
}

}  // namespace astdyn::io::astdys
