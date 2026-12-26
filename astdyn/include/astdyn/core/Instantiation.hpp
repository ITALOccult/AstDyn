/**
 * @file Instantiation.hpp
 * @brief Explicit instantiation of a class template in its source file.
 */
#ifndef ASTDYN_CORE_INSTANTIATION_HPP
#define ASTDYN_CORE_INSTANTIATION_HPP

/// Compiles every member of a class template for the given arguments. The
/// certifier's parser does not read the bare `template class X<Y>;`.
#define ASTDYN_INSTANTIATE_CLASS(...) template class __VA_ARGS__

#endif  // ASTDYN_CORE_INSTANTIATION_HPP
