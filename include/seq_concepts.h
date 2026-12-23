#pragma once

#include <concepts>
#include <cstddef>
#include <iterator>

#include "codon.h"
#include "temple.h"

namespace codon {

// Access helper to private members and functions
struct seq_access {
  template <typename T>
  static constexpr auto storage(T& seq) -> decltype(seq.storage()) {
    return seq.storage();
  }
};

template <typename T, class Container>
concept base_iter_for =
    std::same_as<T, typename Container::base_iterator> ||
    std::same_as<T, typename Container::const_base_iterator>;
template <typename T, class Container>
concept codon_iter_for = std::same_as<T, typename Container::iterator> ||
                         std::same_as<T, typename Container::const_iterator>;

template <typename T>
concept SeqAliases = requires {
  typename T::container;
  typename T::value_type;
} && requires(T& seq, const T& cseq, const typename T::value_type& val) {
  { val.length() } -> std::convertible_to<std::size_t>;
  { seq_access::storage(seq) } -> std::same_as<typename T::container&>;
  { seq_access::storage(cseq) } -> std::same_as<const typename T::container&>;
  { seq_access::storage(cseq).empty() } -> std::same_as<bool>;
  { seq_access::storage(cseq).size() } -> std::convertible_to<std::size_t>;
  { seq_access::storage(cseq).capacity() } -> std::convertible_to<std::size_t>;
};

template <typename T>
concept SeqCodonIterable = requires(T& seq, const T& cseq) {
  typename T::iterator;
  typename T::const_iterator;
  { seq.begin() } -> std::same_as<typename T::iterator>;
  { seq.end() } -> std::same_as<typename T::iterator>;
  { seq.cbegin() } -> std::same_as<typename T::const_iterator>;
  { seq.cend() } -> std::same_as<typename T::const_iterator>;
  { cseq.cbegin() } -> std::same_as<typename T::const_iterator>;
  { cseq.cend() } -> std::same_as<typename T::const_iterator>;
};

template <typename T>
concept SeqBaseIterable = requires(T& seq, const T& cseq) {
  typename T::base_iterator;
  typename T::const_base_iterator;
  { seq.base_begin() } -> std::same_as<typename T::base_iterator>;
  { seq.base_end() } -> std::same_as<typename T::base_iterator>;
  { seq.base_cbegin() } -> std::same_as<typename T::const_base_iterator>;
  { seq.base_cend() } -> std::same_as<typename T::const_base_iterator>;
  { cseq.base_cbegin() } -> std::same_as<typename T::const_base_iterator>;
  { cseq.base_cend() } -> std::same_as<typename T::const_base_iterator>;
};

template <typename T>
concept SeqIterable = SeqCodonIterable<T> && SeqBaseIterable<T>;

template <typename T>
concept SeqBidirectionalIterable =
    SeqIterable<T> && std::bidirectional_iterator<typename T::iterator> &&
    std::bidirectional_iterator<typename T::const_iterator> &&
    std::bidirectional_iterator<typename T::base_iterator> &&
    std::bidirectional_iterator<typename T::const_base_iterator>;

template <typename T>
concept SeqRandomAccessIterable =
    SeqBidirectionalIterable<T> &&
    std::random_access_iterator<typename T::iterator> &&
    std::random_access_iterator<typename T::const_iterator> &&
    std::random_access_iterator<typename T::base_iterator> &&
    std::random_access_iterator<typename T::const_base_iterator>;

// Base iterator will never be more than random access
template <typename T>
concept SeqContiguousIterable =
    SeqRandomAccessIterable<T> &&
    std::contiguous_iterator<typename T::iterator> &&
    std::contiguous_iterator<typename T::const_iterator>;

template <typename T>
concept SeqInsertable =
    SeqIterable<T> &&
    requires(T& seq, typename T::iterator it, typename T::base_iterator bit,
             base lval_base, Codon lval_cdn, const T& lval_seq) {
      { seq.insert(it, lval_base) } -> std::same_as<typename T::base_iterator>;
      { seq.insert(bit, lval_base) } -> std::same_as<typename T::base_iterator>;
      { seq.insert(it, lval_cdn) } -> std::same_as<typename T::base_iterator>;
      { seq.insert(bit, lval_cdn) } -> std::same_as<typename T::base_iterator>;
      { seq.insert(it, lval_seq) } -> std::same_as<typename T::base_iterator>;
      { seq.insert(bit, lval_seq) } -> std::same_as<typename T::base_iterator>;
    };

template <typename T>
concept SeqErasable =
    SeqIterable<T> && requires(T& seq, typename T::iterator it,
                               typename T::base_iterator bit, std::size_t n) {
      { seq.erase(it, it) } -> std::same_as<typename T::base_iterator>;
      { seq.erase(it, bit) } -> std::same_as<typename T::base_iterator>;
      { seq.erase(it, n) } -> std::same_as<typename T::base_iterator>;
      { seq.erase(bit, it) } -> std::same_as<typename T::base_iterator>;
      { seq.erase(bit, bit) } -> std::same_as<typename T::base_iterator>;
      { seq.erase(bit, n) } -> std::same_as<typename T::base_iterator>;
    };

template <typename T>
concept SeqAccess = requires(T& seq, const T& cseq, std::size_t n) {
  { seq.front() } -> std::same_as<typename T::value_type&>;
  { seq.back() } -> std::same_as<typename T::value_type&>;
  { seq[n] } -> std::same_as<typename T::value_type&>;
  { cseq.front() } -> std::same_as<const typename T::value_type&>;
  { cseq.back() } -> std::same_as<const typename T::value_type&>;
  { cseq[n] } -> std::same_as<const typename T::value_type&>;
};

template <typename T>
concept SeqAppendable =
    back_insertable<T> &&
    requires(T& seq, base lval_base, Codon lval_cdn, const T& lval_seq) {
      { seq.push_back(lval_base) } -> std::same_as<void>;
      { seq.push_back(lval_cdn) } -> std::same_as<void>;
      { seq.push_back(lval_seq) } -> std::same_as<void>;
      { seq.push_back(std::declval<base>()) } -> std::same_as<void>;
      { seq.push_back(std::declval<Codon>()) } -> std::same_as<void>;
      { seq.push_back(std::declval<T>()) } -> std::same_as<void>;
    };

template <class T>
concept SeqVec =
    SeqAliases<T> && std::convertible_to<typename T::value_type, Codon> &&
    std::same_as<typename T::container, std::vector<Codon>> &&
    std::default_initializable<T> && SeqAppendable<T> &&
    SeqRandomAccessIterable<T> && SeqInsertable<T> && SeqErasable<T> &&
    SeqAccess<T>;

}  // namespace codon
