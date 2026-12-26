/**
 * @file MemberPointer.hpp
 * @brief Name of the pointer-to-member type of a class.
 */
#ifndef ASTDYN_CORE_MEMBER_POINTER_HPP
#define ASTDYN_CORE_MEMBER_POINTER_HPP

namespace astdyn {

/// Declared only, for its type: a pointer to a Value member of Owner.
template <typename Owner, typename Value>
Value Owner::*member_pointer();

/// Pointer to a member of type Value of the class Owner, inherited ones
/// included.
template <typename Owner, typename Value>
using MemberPointer = decltype(member_pointer<Owner, Value>());

}  // namespace astdyn

#endif  // ASTDYN_CORE_MEMBER_POINTER_HPP
