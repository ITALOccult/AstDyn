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
#include "astdyn/core/ProcessWide.hpp"
#include <string>

namespace astdyn::catalog {

/// Throws @p NotInitialized unless @p is_initialized.
template <class NotInitialized>
[[deprecated("use CatalogDirectory; will be removed by 2027-03-01")]]
// uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
void require_initialized(bool is_initialized) {
    if (!is_initialized) throw NotInitialized{};
}

/// The empty answer of a catalog; throws @p NotInitialized unless
/// @p is_initialized.
template <class NotInitialized>
[[deprecated("use CatalogDirectory; will be removed by 2027-03-01")]]
// uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
std::vector<Star> no_stars(bool is_initialized) {
    if (!is_initialized) throw NotInitialized{};
    return {};
}

/// Data directory of a catalog, known from initialize() on.
template <class NotInitialized>
class CatalogDirectory {
public:
    /// Directory given to initialize().
    const std::string& data_dir() const noexcept { return data_dir_; }
    /// Whether initialize() has been called.
    bool is_initialized() const noexcept { return initialized_; }

protected:
    /// Throws @p NotInitialized before initialize().
    void require_directory() const {
        if (!initialized_) throw NotInitialized{};
    }

    /// The empty answer of a catalog; throws before initialize().
    std::vector<Star> no_star_found() const {
        require_directory();
        return {};
    }

    std::string data_dir_;
    bool initialized_ = false;
};

/// Catalog without stars, that knows only its data directory.
template <class NotInitialized>
class EmptyCatalog : public StellarCatalog,
                     public CatalogDirectory<NotInitialized> {
public:
    std::vector<Star> query_cone(const ConeQuery&) const override {
        return no_star_found();
    }

    std::vector<Star> query_corridor(const CorridorQuery&) const override {
        return no_star_found();
    }

    std::vector<Star> query_orbit(const OrbitQuery&,
                                  ProgressCallback = nullptr) const override {
        return no_star_found();
    }

    std::optional<Star> by_source_id(int64_t) const override {
        require_directory();
        return std::nullopt;
    }

    std::optional<Star> by_name(const std::string&) const override {
        require_directory();
        return std::nullopt;
    }

protected:
    using CatalogDirectory<NotInitialized>::no_star_found;
    using CatalogDirectory<NotInitialized>::require_directory;
};

/**
 * @brief Singleton catalog that answers every query with no star.
 * @tparam Catalog        the concrete catalog (CRTP); it befriends this base.
 * @tparam NotInitialized exception thrown before initialize().
 */
template <class Catalog, class NotInitialized>
class StubCatalog : public EmptyCatalog<NotInitialized> {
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
        if (!inst.initialized_) throw NotInitialized{};
        return inst;
    }

    /// Forgets the data directory.
    static void shutdown() noexcept {
        auto& inst = get_instance();
        inst.initialized_ = false;
        inst.data_dir_.clear();
    }

protected:
    using EmptyCatalog<NotInitialized>::data_dir_;
    using EmptyCatalog<NotInitialized>::initialized_;

private:
    /// Its member can use the private constructor of the befriended catalog.
    struct Shared {
        Catalog catalog;
    };

    static Catalog& get_instance() {
        return core::process_wide<Shared>().catalog;
    }
};

}  // namespace astdyn::catalog

#endif  // ASTDYN_CATALOG_STUB_CATALOG_HPP
