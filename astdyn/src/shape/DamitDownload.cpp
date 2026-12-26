#include "DamitDownload.hpp"

#include "../io/HttpTransfer.hpp"
#include "ShapeConstants.hpp"
#include "astdyn/io/FailedDownloads.hpp"
#include "astdyn/io/NetworkPolicy.hpp"

#include <curl/curl.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <thread>

namespace astdyn::shape {

namespace {

size_t received(char* data, size_t size, size_t count, void* text) {
    const size_t byte_count = size * count;
    static_cast<std::string*>(text)->append(data, byte_count);
    return byte_count;
}

/// One GET; nullopt on any failure, HTTP errors included.
std::optional<std::string> answer_at(const std::string& url) {
    const std::unique_ptr<CURL, decltype(&curl_easy_cleanup)> curl(
        curl_easy_init(), &curl_easy_cleanup);
    if (!curl) return std::nullopt;
    std::string text;
    curl_easy_setopt(curl.get(), CURLOPT_URL, url.c_str());
    curl_easy_setopt(curl.get(), CURLOPT_WRITEFUNCTION, received);
    curl_easy_setopt(curl.get(), CURLOPT_WRITEDATA, &text);
    curl_easy_setopt(curl.get(), CURLOPT_FOLLOWLOCATION, 1L);
    curl_easy_setopt(curl.get(), CURLOPT_FAILONERROR, 1L);
    curl_easy_setopt(curl.get(), CURLOPT_TIMEOUT, DOWNLOAD_TIMEOUT_S);
    if (io::transfer_failure(curl.get()) || text.empty()) return std::nullopt;
    return text;
}

}  // namespace

std::optional<std::string> text_if_served(const std::string& url) {
    if (io::is_offline_mode())
        throw std::runtime_error("not in the local copy (off-line): " + url);
    for (int attempt = 1; attempt <= DOWNLOAD_ATTEMPTS; ++attempt) {
        std::this_thread::sleep_for(
            std::chrono::milliseconds(attempt * REQUEST_PAUSE_MS));
        if (auto text = answer_at(url)) return text;
    }
    return std::nullopt;
}

std::string downloaded_text(const std::string& url) {
    if (auto text = text_if_served(url)) return *text;
    io::note_failed_download("DAMIT", "no valid answer from " + url);
    throw std::runtime_error("no valid answer from " + url);
}

void store_text(const std::string& path, const std::string& text) {
    namespace fs = std::filesystem;
    fs::create_directories(fs::path(path).parent_path());
    const std::string partial = path + ".partial";
    std::ofstream file(partial, std::ios::binary);
    file << text;
    file.close();
    if (file.fail()) throw std::runtime_error("cannot write " + partial);
    fs::rename(partial, path);
}

}  // namespace astdyn::shape
