/**
 * @file StubCatalog.hpp
 * @brief Singleton base of the catalogs whose readers are not written yet.
 *
 * UCAC4, Tycho-2 and Hipparcos share the same behaviour until their file
 * readers exist: initialize() records the data directory, every query
 * checks the initialization and returns no star. Keeping it in one place
 * avoids three copies of the same stub (DRY).
 */

#ifndef ASTDYN_CATALOG_STUB_CATALOG_HPP
#define ASTDYN_CATALOG_STUB_CATALOG_HPP

#include "astdyn/catalog/StellarCatalog.hpp"
#include <string>

namespace astdyn::catalog {

/// Throws @p NotInitialized unless @p is_initialized.
template <class NotInitialized>
void require_initialized(bool is_initialized) {
    if (!is_initialized) throw NotInitialized{};
}

/**
 * @brief Singleton catalog that answers every query with no star.
 * @tparam Catalog        the concrete catalog (CRTP); it befriends this base.
 * @tparam NotInitialized exception thrown before initialize().
 */
template <class Catalog, class NotInitialized>
class StubCatalog : public StellarCatalog {
public:
    /// Records the catalog data directory; no file is read yet.
    static void initialize(const std::string& data_dir) {
        auto& inst = get_instance();
        inst.data_dir_ = data_dir;
        inst.initialized_ = true;
    }

    /// The singleton; throws NotInitialized before initialize().
    static Catalog& instance() {
        auto& inst = get_instance();
        require_initialized<NotInitialized>(inst.initialized_);
        return inst;
    }

    /// Forgets the data directory.
    static void shutdown() noexcept {
        auto& inst = get_instance();
        inst.initialized_ = false;
        inst.data_dir_.clear();
    }

    std::vector<Star> query_cone(const ConeQuery&) const override {
        return no_stars();
    }

    std::vector<Star> query_corridor(const CorridorQuery&) const override {
        return no_stars();
    }

    std::vector<Star> query_orbit(
        const OrbitQuery&, ProgressCallback = nullptr) const override {
        return no_stars();
    }

    std::optional<Star> by_source_id(int64_t) const override {
        require_initialized<NotInitialized>(initialized_);
        return std::nullopt;
    }

    std::optional<Star> by_name(const std::string&) const override {
        require_initialized<NotInitialized>(initialized_);
        return std::nullopt;
    }

    /// Directory given to initialize().
    const std::string& data_dir() const noexcept { return data_dir_; }
    /// Whether initialize() has been called.
    bool is_initialized() const noexcept { return initialized_; }

private:
    static Catalog& get_instance() {
        static Catalog instance;
        return instance;
    }

    std::vector<Star> no_stars() const {
        require_initialized<NotInitialized>(initialized_);
        return {};
    }

    std::string data_dir_;
    bool initialized_ = false;
};

}  // namespace astdyn::catalog

#endif  // ASTDYN_CATALOG_STUB_CATALOG_HPP
