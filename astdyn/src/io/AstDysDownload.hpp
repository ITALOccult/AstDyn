#pragma once
/// Download of the AstDyS files of a numbered asteroid.

#include <string>

namespace astdyn::io::astdys {

/// Local paths of the downloaded AstDyS files.
struct DownloadedFiles {
    std::string elements_path;
    std::string observations_path;
};

/// Downloads the .oel and .rwo files of a numbered asteroid into a folder.
/// Throws when the name holds no number or a download fails.
DownloadedFiles download_numbered(const std::string& object_name,
                                  const std::string& download_dir);

}  // namespace astdyn::io::astdys
