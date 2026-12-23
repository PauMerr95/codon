#pragma once

#include <concepts>
#include <cstddef>

#include "seq_concepts.h"

namespace codon {

struct sequence_tag {};

// How to use:
// 1. Name hiding with "using seq_helper::push_back;" will block all of the
// push_back versions
// 2. Must provide:
//    - value_type, container
//    - iterator, base_iterator, const_iterator, const_base_iterator
//    - conversion from base_iterator to iterator
//    - begin(), end(), cbegin(), cend()
//    - base_begin(), base_end(), base_cbegin(), base_cend()
//    - storage() as private with friend option for class seq_access
//    - provide primitives: push_back, insert, subseq and erase
template <class Derived>
class seq_helper : public sequence_tag {
  constexpr Derived& self() noexcept { return static_cast<Derived&>(*this); }
  constexpr const Derived& self() const noexcept {
    return static_cast<const Derived&>(*this);
  }

  constexpr decltype(auto) store() { return seq_access::storage(self()); }
  constexpr decltype(auto) store() const { return seq_access::storage(self()); }

  // Reduction for mutable iterators to base_iterators
  // end() will map to base_end()
  template <typename Iter, typename Self = Derived>
  typename Self::base_iterator to_base_iter(Iter it) {
    if constexpr (std::same_as<Iter, typename Self::base_iterator>) {
      return it;
    } else {
      if (it == self().end()) return self().base_end();
      return static_cast<typename Self::base_iterator>(it);
    }
  }
  // Reduction for const iterators to const base_iterators
  // end() will map to base_end()
  template <typename Iter, typename Self = Derived>
  typename Self::const_base_iterator to_const_base_iter(Iter it) const {
    if constexpr (codon_iter_for<Iter, Self>) {
      if (typename Self::const_iterator(it) == self().cend())
        return self().base_cend();
    }
    return static_cast<typename Self::const_base_iterator>(it);
  }

 public:
  [[nodiscard]] constexpr bool empty() const { return store().empty(); }
  [[nodiscard]] constexpr std::size_t size() const { return store().size(); }
  [[nodiscard]] constexpr std::size_t capacity() const {
    return store().capacity();
  }

  [[nodiscard]] friend bool operator==(const Derived& lhs, const Derived& rhs) {
    return lhs.store() == rhs.store();
  };
  [[nodiscard]] constexpr decltype(auto) operator[](std::size_t N) {
    return store()[N];
  }
  [[nodiscard]] constexpr decltype(auto) operator[](std::size_t N) const {
    return store()[N];
  }
  [[nodiscard]] constexpr decltype(auto) front() { return store().front(); }
  [[nodiscard]] constexpr decltype(auto) front() const {
    return store().front();
  }
  [[nodiscard]] constexpr decltype(auto) back() { return store().back(); }
  [[nodiscard]] constexpr decltype(auto) back() const { return store().back(); }

  // Primitives helpers

  // codon iterator reduction to base_iterator for insertion
  // Using constraint to avoid implicit reduction
  // cutout size specified for codons!
  template <typename Iter, typename Insert, class Self = Derived>
    requires std::same_as<Iter, typename Self::iterator>
  typename Self::base_iterator insert(Iter pos, const Insert& in) {
    return self().insert(to_base_iter(pos), in);
  }

  // codon iterator reduction to base_iterator for insertion
  template <typename Iter, typename Sentinel, class Self = Derived>
    requires codon_iter_for<Iter, Self> &&
             (codon_iter_for<Sentinel, Self> || base_iter_for<Sentinel, Self> ||
              std::convertible_to<Sentinel, std::size_t>)
  Self subseq(Iter start, Sentinel stop) const {
    if constexpr (codon_iter_for<Sentinel, Self> ||
                  base_iter_for<Sentinel, Self>) {
      return self().subseq(to_const_base_iter(start), to_const_base_iter(stop));
    } else {
      // integral variant
      return self().subseq(to_const_base_iter(start),
                           to_const_base_iter(start + stop));
    }
  }

  // codon iterator reduction to base_iterator for erasure
  // Using constraint to avoid implicit reduction
  // cutout size specified for codons!
  template <typename Iter, typename Sentinel, class Self = Derived>
    requires std::same_as<Iter, typename Self::iterator> &&
             (std::same_as<Sentinel, typename Self::base_iterator> ||
              std::same_as<Sentinel, typename Self::iterator> ||
              std::convertible_to<Sentinel, std::size_t>)
  typename Self::base_iterator erase(Iter start, Sentinel stop) {
    if constexpr (std::same_as<Sentinel, typename Self::base_iterator>) {
      return self().erase(to_base_iter(start), stop);
    } else if constexpr (std::same_as<Sentinel, typename Self::iterator>) {
      return self().erase(to_base_iter(start), to_base_iter(stop));
    } else {
      return self().erase(to_base_iter(start), to_base_iter(start + stop));
    }
  }

  // codon iterator reduction to base_iterator for erasure
  // Using constraint to avoid implicit reduction
  // cutout size specified for bases!
  template <typename Iter, typename Sentinel, class Self = Derived>
    requires std::same_as<Iter, typename Self::base_iterator> &&
             (std::same_as<Sentinel, typename Self::iterator> ||
              std::convertible_to<Sentinel, std::size_t>)
  typename Self::base_iterator erase(Iter start, Sentinel stop) {
    if constexpr (std::same_as<Sentinel, typename Self::iterator>) {
      return self().erase(start, to_base_iter(stop));
    } else {
      return self().erase(to_base_iter(start), static_cast<std::size_t>(stop));
    }
  }

  // codon iterator reduction to base_iterator for flipping
  template <typename Init, typename Sentinel, class Self = Derived>
    requires(codon_iter_for<Sentinel, Self> || base_iter_for<Sentinel, Self>) &&
            (codon_iter_for<Init, Self> || base_iter_for<Init, Self>)
            // don't generate on double (const_)base_iterator (user defined)
            && (!(base_iter_for<Init, Self> && base_iter_for<Sentinel, Self>))
  [[nodiscard]] Self flip(Init start, Sentinel stop) const {
    return self().flip(to_const_base_iter(start), to_const_base_iter(stop));
  }

  [[nodiscard]] decltype(auto) flip() const {
    return self().flip(self().base_cbegin(), self().base_cend());
  }

  void flip_inplace() {
    self().flip_inplace(self().base_begin(), self().base_end());
  }

  // codon iterator reduction to base_iterator for flipping inplace
  template <typename Init, typename Sentinel, class Self = Derived>
    requires(std::same_as<Sentinel, typename Self::base_iterator> ||
             std::same_as<Sentinel, typename Self::iterator>) &&
            (std::same_as<Init, typename Self::iterator> ||
             std::same_as<Init, typename Self::base_iterator>)
            // don't generate on double base_iterator (user defined)
            && (!(std::same_as<Init, typename Self::base_iterator> &&
                  std::same_as<Sentinel, typename Self::base_iterator>))
  void flip_inplace(Init start, Sentinel stop) {
    self().flip_inplace(to_base_iter(start), to_base_iter(stop));
  }

 protected:  // makes the class abstract
  seq_helper() = default;
  seq_helper(const seq_helper&) = default;
  seq_helper(seq_helper&&) = default;
  seq_helper& operator=(const seq_helper&) = default;
  seq_helper& operator=(seq_helper&&) = default;
  ~seq_helper() = default;

};  // class seq_helper

}  // namespace codon
