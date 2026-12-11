#include "UnifiedCatalogState.hpp"

#include <iostream>

namespace ioc::gaia {

namespace {

using Fields = std::map<std::string, std::string>;
using CatalogType = GaiaCatalogConfig::CatalogType;

bool has_field(const Fields& fields, const char* key) {
    return fields.find(key) != fields.end();
}

bool configure_multifile(UnifiedCatalogState& state, Fields& fields) {
    state.config.catalog_type = CatalogType::MULTIFILE_V2;
    state.config.multifile_directory = fields["multifile_directory"];
    if (has_field(fields, "max_cached_chunks"))
        state.config.max_cached_chunks =
            std::stoull(fields["max_cached_chunks"]);
    return unified::open_multifile(state.backends, state.config);
}

bool configure_compressed(UnifiedCatalogState& state, Fields& fields) {
    state.config.catalog_type = CatalogType::COMPRESSED_V2;
    state.config.compressed_file_path = fields["compressed_file_path"];
    return unified::open_compressed(state.backends,
                                    state.config.compressed_file_path);
}

bool configure_online(UnifiedCatalogState& state, Fields& fields) {
    state.config.catalog_type = CatalogType::ONLINE_ESA;
    if (has_field(fields, "timeout_seconds"))
        state.config.timeout_seconds = std::stoi(fields["timeout_seconds"]);
    if (has_field(fields, "server_url"))
        state.config.server_url = fields["server_url"];
    return unified::open_online(state.backends, state.config);
}

bool configure_sqlite(UnifiedCatalogState& state, Fields& fields) {
    state.config.catalog_type = CatalogType::SQLITE_DR3;
    state.config.sqlite_file_path = fields["sqlite_file_path"];
    return unified::open_sqlite(state.backends,
                                state.config.sqlite_file_path);
}

using Configurer = bool (*)(UnifiedCatalogState&, Fields&);

struct CatalogKind {
    const char* name;
    Configurer configure;
};

const CatalogKind CATALOG_KINDS[] = {
    {"multifile_v2", configure_multifile},
    {"compressed_v2", configure_compressed},
    {"online_esa", configure_online},
    {"sqlite_dr3", configure_sqlite},
};

}  // namespace

bool UnifiedCatalogState::configure(Fields& fields) {
    const std::string type = fields["catalog_type"];
    for (const CatalogKind& kind : CATALOG_KINDS) {
        if (type == kind.name) return kind.configure(*this, fields);
    }
    std::cerr << "Unknown catalog type: " << type << std::endl;
    return false;
}

}  // namespace ioc::gaia
