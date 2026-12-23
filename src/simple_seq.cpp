#include "simple_seq.h"

#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <exception>
#include <format>
#include <iterator>
#include <limits>
#include <queue>
#include <string_view>
#include <utility>
#include <vector>

#include "cdn_errors.h"
#include "codon.h"

using namespace codon;
constexpr inline std::size_t max_uLL{std::numeric_limits<std::size_t>::max()};

// ITERATORS

simple_seq::iterator simple_seq::begin() { return iterator(seq.data()); }
simple_seq::iterator simple_seq::end() {
  return iterator(seq.data() + seq.size());
}
simple_seq::const_iterator simple_seq::begin() const { return cbegin(); }
simple_seq::const_iterator simple_seq::end() const { return cend(); }
simple_seq::const_iterator simple_seq::cbegin() const {
  return const_iterator(seq.data());
}
simple_seq::const_iterator simple_seq::cend() const {
  return const_iterator(seq.data() + seq.size());
}

simple_seq::base_iterator simple_seq::base_begin() {
  return {seq.data(), shift::ZERO};
}
simple_seq::base_iterator simple_seq::base_end() {
  if (empty()) return base_begin();
  if (back().is_full()) return {seq.data() + seq.size(), shift::ZERO};
  return {&back(), static_cast<shift>(back().length())};
}
simple_seq::const_base_iterator simple_seq::base_begin() const {
  return base_cbegin();
}
simple_seq::const_base_iterator simple_seq::base_end() const {
  return base_cend();
};
simple_seq::const_base_iterator simple_seq::base_cbegin() const {
  return {seq.data(), shift::ZERO};
}
simple_seq::const_base_iterator simple_seq::base_cend() const {
  if (empty()) return base_begin();
  if (back().is_full()) return {seq.data() + seq.size(), shift::ZERO};
  return {&back(), static_cast<shift>(seq.back().length())};
}

// CONSTRUCTOR

simple_seq::simple_seq(std::string_view input, IO_FORMAT fmt) {
  if (input.empty())
    throw CodonSeqError("simple_seq(string_view input, IO_FORMAT fmt)",
                        "Received empty input received.");
  if (fmt == fna_DNA) {
    int remainder_size = input.length() % 3;
    bool all_codons_full{remainder_size == 0};

    this->seq.reserve(static_cast<std::size_t>(
        (all_codons_full) ? static_cast<int>(input.length() / 3)
                          : static_cast<int>(input.length() / 3 + 1)));

    for (std::size_t n_cdns{0}; n_cdns < input.length() / 3; ++n_cdns) {
      std::string_view substring{input.substr(n_cdns * 3, 3)};
      this->seq.emplace_back(Codon{substring});
    }

    if (!all_codons_full) {
      this->seq.emplace_back(
          Codon(input.substr(input.length() - remainder_size)));
    }
    return;
  }
  if (fmt == cdn_ASCII) {
    this->seq.reserve(input.size());
    for (const char& enc_char : input) {
      this->seq.emplace_back(Codon(enc_char));
    }
    return;
  }
  throw CodonSeqError(
      "simple_seq::Seq(string_view, IO_FORMAT)",
      std::format("Codon constructor expected IO_FORMAT::fna_DNA"
                  " or IO_FORMAT::cdn_ASCII, but received '{}'",
                  enum_to_strv(fmt)));
}

std::string simple_seq::to_string(IO_FORMAT fmt, std::string_view dlm) const {
  int len_dml = dlm.size();
  std::string out;
  std::string delimiter(dlm);
  out.reserve(this->length() * static_cast<std::size_t>(3 + len_dml));
  for (const Codon& cdn : this->seq) out += (cdn.to_string(fmt) + delimiter);
  if (len_dml > 0) out.erase(out.end() - len_dml, out.end());
  out.shrink_to_fit();
  return out;
}

// Shifts the alignment of the sequence by specified amount % 3 to the left.
// Underlying operations can throw if sequence is 'gappy'
void codon::simple_seq::lshift_inplace(std::size_t amount) {
  if (this->seq.empty()) {
    throw CodonSeqError("simple_seq::lshift_inplace(size_t)",
                        "Sequence is empty and cannot be shifted.");
  }
  int n = static_cast<int>(amount % 3);
  if (!n) return;
  if (this->front().is_full() || this->front().length() + n > 3) {
    throw CodonSeqError("simple_seq::lshift_inplace(size_t)",
                        "Operation exceeds available space in first element.");
  }
  base hopping_base;
  while (n-- > 0) {
    hopping_base = back().pop(shift::ZERO);
    auto begin = seq.rbegin() + 1;
    auto final = seq.rend() - 1;
    std::for_each(begin, final, [&hopping_base](Codon& cdn) {
      hopping_base = cdn.squeeze_right(hopping_base);
    });
    this->front().insert_right(hopping_base);
    if (this->back().is_empty()) seq.pop_back();
  }
}

// Shifts the alignment of the sequence by specified amount % 3 to the right.
// Underlying operations can throw if sequence is 'gappy'
void simple_seq::rshift_inplace(std::size_t amount) {
  if (this->seq.empty()) {
    throw CodonSeqError("simple_seq::rshift_inplace(size_t)",
                        "Sequence is empty and cannot be shifted.");
  }
  int n = static_cast<int>(amount % 3);
  if (!n) return;
  base hopping_base;
  while (n-- > 0) {
    hopping_base = this->front().pop();
    auto begin = this->seq.begin() + 1;
    auto final = this->seq.end() - 1;
    std::for_each(begin, final, [&hopping_base](Codon& cdn) {
      hopping_base = cdn.squeeze_left(hopping_base);
    });
    if (final->is_full()) {
      hopping_base = final->squeeze_left(hopping_base);
      this->seq.emplace_back(Codon(hopping_base));
    } else {
      final->insert_left(hopping_base);
    }
    if (this->front().is_empty()) this->seq.erase(this->seq.begin());
  }
}

// Returns a shifted copy of the sequence,
// which will be shifted by specified amount % 3 to the left.
// Underlying operations can throw if sequence is 'gappy'
simple_seq simple_seq::lshift(std::size_t amount) {
  simple_seq tmp = this;
  tmp.lshift_inplace(amount);
  return tmp;
}

// Returns a shifted copy of the sequence,
// which will be shifted by specified amount % 3 to the left.
// Underlying operations can throw if sequence is 'gappy'
simple_seq simple_seq::rshift(std::size_t amount) {
  simple_seq tmp = this;
  tmp.rshift_inplace(amount);
  return tmp;
}

codon::simple_seq simple_seq::reverse() const {
  simple_seq tmp{this};
  tmp.reverse_inplace();
  return tmp;
}
simple_seq simple_seq::deep_reverse() const {
  simple_seq tmp{this};
  tmp.deep_reverse_inplace();
  return tmp;
}
void simple_seq::reverse_inplace() { this->reverse_inplace(begin(), end()); }
void simple_seq::deep_reverse_inplace() {
  this->deep_reverse_inplace(base_begin(), base_end());
}

simple_seq simple_seq::reverse(simple_seq::const_iterator it_start,
                               simple_seq::const_iterator it_end) const {
  simple_seq tmp{this};
  auto tmp_start = std::next(tmp.begin(), std::distance(cbegin(), it_start));
  auto tmp_end = std::next(tmp.begin(), std::distance(cbegin(), it_end));
  tmp.reverse_inplace(tmp_start, tmp_end);
  return tmp;
}

simple_seq simple_seq::deep_reverse(
    simple_seq::const_base_iterator bIt_start,
    simple_seq::const_base_iterator bIt_end) const {
  simple_seq tmp{this};
  auto tmp_start =
      std::next(tmp.base_begin(), std::distance(base_begin(), bIt_start));
  auto tmp_end =
      std::next(tmp.base_begin(), std::distance(base_begin(), bIt_end));
  tmp.deep_reverse_inplace(tmp_start, tmp_end);
  return tmp;
}

void simple_seq::reverse_inplace(simple_seq::iterator it_start,
                                 simple_seq::iterator it_end) {
  if (it_start < this->begin() || it_end > this->end()) {
    throw CodonSeqError(
        "simple_seq::reverse_inplace(iterator, iterator)",
        "Passed iterators are out of bound and exceed sequence.");
  }
  if (it_start > it_end) {
    throw CodonSeqError(
        "simple_seq::reverse_inplace(iterator, iterator)",
        "Iterators are passed in wrong order: it_start > it_end.");
  }
  if (!std::prev(it_end)->is_full() && it_start != this->begin()) {
    throw CodonSeqError(
        "simple_seq::reverse_inplace(iterator, iterator)",
        std::format(
            "The final codon is incomplete and cannot be swapped "
            "with the specified start without creating a gap and violating "
            "Seq invariant:\n'All Codons except for first and last are "
            "full'\n\n"
            "======={}====//===={}\n"
            "~~~~~~~^^^~~~~~~~~~~{}",
            it_start->to_strv(), std::prev(it_end)->to_strv(),
            std::string(std::prev(it_end)->length(), '^')));
  }
  std::ranges::reverse(it_start, it_end);
}

void simple_seq::deep_reverse_inplace(
    codon::simple_seq::base_iterator bIt_start,
    codon::simple_seq::base_iterator bIt_end) {
  if (bIt_start < this->base_begin() || bIt_end > this->base_end()) {
    throw CodonSeqError(
        "simple_seq::deep_reverse_inplace(base_iterator, base_iterator)",
        "Passed iterators are out of bound and exceed sequence.");
  }
  if (bIt_start > bIt_end) {
    throw CodonSeqError(
        "simple_seq::deep_reverse_inplace(base_iterator, base_iterator)",
        "Iterators are passed in wrong order: it_start > it_end.");
  }
  std::ranges::reverse(bIt_start, bIt_end);
}

// Copies and returns a variant sequence with the specified range flipped
simple_seq simple_seq::flip(codon::simple_seq::const_base_iterator start,
                            codon::simple_seq::const_base_iterator stop) const {
  simple_seq tmp{*this};
  auto tmp_start = tmp.base_begin() + (std::distance(base_begin(), start));
  auto tmp_stop = tmp.base_begin() + (std::distance(base_begin(), stop));
  tmp.flip_inplace(tmp_start, tmp_stop);
  return tmp;
}

// Flips the specified range of the sequence inplace
void simple_seq::flip_inplace(simple_seq::base_iterator bIt_start,
                              simple_seq::base_iterator bIt_end) {
  // Not using std::ranges::for_each(start, end, [](auto&&) -> void because
  // thats a hack
  while (bIt_end != bIt_start && bIt_start._shift != ZERO) {
    base_ref bref = *bIt_start++;
    bref.flip_inplace();
  }
  if (bIt_start._ptr < bIt_end._ptr) {
    std::for_each(bIt_start._ptr, bIt_end._ptr,
                  [](Codon& cdn) { cdn.flip_inplace(); });
    bIt_start = simple_seq::base_iterator{bIt_end._ptr, ZERO};
  }
  while (bIt_start != bIt_end) {
    base_ref bref = *bIt_start++;
    bref.flip_inplace();
  }
}

// Inserts a base at the specified location
// Expensive operation
simple_seq::base_iterator simple_seq::insert(simple_seq::base_iterator it,
                                             base base) {
  if (it == base_end()) {
    push_back(base);
    return base_end();
  }
  try {
    codon::Codon& insert_loc = *it.get_ptr();
    std::size_t original_offset = it - base_begin();
    const bool incomplete_insert_loc = !insert_loc.is_full();
    int swaps = insert_loc.length() - static_cast<int>(it.get_shift());
    while (swaps--) {
      codon::base tmp = *it;
      *it = base;
      base = tmp;
      it++;
    }
    if (incomplete_insert_loc) {
      insert_loc.insert_right(base);
      return base_begin() + original_offset + 1;
    }
    auto start = static_cast<simple_seq::iterator>(it);
    if (start == end()) {
      seq.emplace_back(Codon(base));
      return base_begin() + original_offset + 1;
    }
    auto stop = end() - 1;
    std::ranges::for_each(start, stop, [&base](codon::Codon& cdn) {
      base = cdn.squeeze_left(base);
    });
    if (!this->back().is_full()) {
      this->back().insert_left(base);
    } else {
      base = this->back().squeeze_left(base);
      this->seq.emplace_back(codon::Codon(base));
    }
    return base_begin() + original_offset + 1;
  } catch (const std::exception& err) {
    throw CodonSeqError(
        "simple_seq::insert_base(base_iterator, base)",
        std::format(
            "Exception caught during execution:\n"
            "Iterator: {{{}, {}}}\n"
            "Target:   {{{}, {}}}\n"
            "Insert:   '{}'\n"
            "Original Message:\n{}",
            static_cast<std::ptrdiff_t>(it.get_ptr() - this->seq.data()),
            static_cast<int>(it.get_shift()), it.get_ptr()->to_strv(),
            it.get_ptr()->to_strv(cdn_BIN), codon::enum_to_strv(base, NRML),
            err.what()));
  }
}

// Inserts a base at the specified location using a base_iterator.
// Allows for the insertion in the middle or end of a codon.
// Expensive operation
simple_seq::base_iterator simple_seq::insert(simple_seq::base_iterator it,
                                             Codon codon) {
  try {
    // Equivalent to insert_codon with iterator
    std::size_t final_offset = it - base_begin() + codon.length();
    std::queue<codon::base> base_buffer{};
    while (!codon.is_empty()) {
      base_buffer.emplace(codon.pop(shift::ZERO));
    }
    while (it != base_end()) {
      base_buffer.emplace(codon::base(*it));
      *it = base_buffer.front();
      base_buffer.pop();
      ++it;
    }
    while (!base_buffer.empty()) {
      this->push_back(base_buffer.front());
      base_buffer.pop();
    }
    return base_begin() + final_offset;
  } catch (const std::exception& err) {
    throw CodonSeqError(
        "simple_seq::insert_codon(base_iterator, codon)",
        std::format(
            "Exception caught during execution:\n"
            "Iterator: {{{}, {}}}\n"
            "Target:   {{{}, {}}}\n"
            "Insert:   '{}'\n"
            "Original Message:\n{}",
            static_cast<std::ptrdiff_t>(it.get_ptr() - this->seq.data()),
            static_cast<int>(it.get_shift()), it.get_ptr()->to_strv(),
            it.get_ptr()->to_strv(cdn_BIN), codon.to_strv(), err.what()));
  }
}

// Inserts a base at the specified location using a base_iterator.
// Allows for the insertion in the middle or end of a codon.
// Expensive operation
simple_seq::base_iterator simple_seq::insert(simple_seq::base_iterator bIt,
                                             const simple_seq& other) {
  if (!other.size())
    throw CodonSeqError("simple_seq::insert_seq(base_iterator, Seq)",
                        "Invalid Input: Insert is empty.");
  if (&other == this) return insert(bIt, simple_seq{other});
  const auto final_offset = (bIt - base_begin()) + other.length();
  const simple_seq tail = subseq(bIt, base_end());
  erase(bIt, base_end());
  seq.reserve(seq.size() + other.size() + tail.size());
  push_back(other);
  if (!tail.empty()) push_back(tail);
  return base_begin() + final_offset;
}

void simple_seq::push_back(base base) {
  if (!size() || back().is_full()) {
    seq.emplace_back(codon::Codon(base));
  } else {
    back().insert_right(base);
  }
}

void simple_seq::push_back(Codon codon) {
  if (!this->size() || back().is_full()) {
    this->seq.emplace_back(std::move(codon));
  } else {
    while (!codon.is_empty()) {
      if (this->seq.back().is_full()) {
        this->seq.emplace_back(std::move(codon));
        return;
      }
      this->back().insert_right(codon.pop(shift::ZERO));
    }
  }
}

void simple_seq::push_back(simple_seq&& other) {
  if (seq.empty()) {
    seq = std::move(other.seq);
    return;
  }
  push_back(std::as_const(other));
}

void simple_seq::push_back(const simple_seq& sequence) {
  if (this->seq.empty()) {
    seq = sequence.seq;
    return;
  }
  if (!sequence.size())
    throw CodonSeqError(
        "simple_seq::push_back(Seq)",
        "Invalid Input: Sequence is empty.\n"
        "Operation is disallowed because it would increase risk to invalidate "
        "Seq invariant:\n'All Codons except for first and last are full'");

  this->seq.reserve(this->size() + sequence.size());
  std::ranges::for_each(sequence, [&](const Codon& cdn) { push_back(cdn); });
}

Codon simple_seq::pop_back() {
  if (seq.empty())
    throw CodonSeqError("simple_seq::pop_back()", "Sequence is empty");
  Codon tmp = back();
  seq.pop_back();
  return tmp;
}

simple_seq::base_iterator simple_seq::erase(simple_seq::base_iterator from,
                                            std::size_t size) {
  if ((from + size) > base_end())
    throw CodonSeqError(
        "simple_seq::erase(base_iter, size_t)",
        std::format("Passed cutout length of '{}' supersedes available length "
                    "of sequence tail after base_iter.",
                    size));
  return erase(from, from + size);
}
/*
void simple_seq::close_gap(simple_seq::iterator left,
                           simple_seq::iterator right) {
  using base_buffer = std::queue<base>;
  bool voids_generated{false};

  while (right != end() && right->is_empty()) {
    right++;
    voids_generated = true;
  }
  while (left != right && left->is_empty()) {
    left++;
    voids_generated = true;
  }
  while (right != end() && !left->is_full()) {
    left->insert_right(right->pop(ZERO));
    if (right->is_empty()) {
      voids_generated = true;
      right++;
    }
  }
  if (right != end()) {
   left = right;
    right = end() - 1;
    base_buffer buff{};
    int n = 3 - left->length();
    while (right != left) {
      for (int i{0}; i < n; ++i) {
        while (right->is_empty() && right != left) {
          voids_generated = true;
          --right;
        }
        if (right == left) {
          break;
        }
        if (static_cast<int>(buff.size()) < n) {
          buff.push(right->pop(ZERO));
        } else {
          buff.push(right->squeeze_right(buff.front()));
          buff.pop();
        }
      }
    }
    while (buff.size()) {
      left->insert_right(buff.front());
      buff.pop();
    }
  } // if (right != end())
  if (voids_generated) {
    std::erase_if(seq, [](Codon& cdn){ return cdn.is_empty(); });
  }
}
*/
simple_seq::base_iterator simple_seq::erase(simple_seq::base_iterator from,
                                            simple_seq::base_iterator until) {
  if (from < base_begin() || until > base_end() || from > until)
    throw CodonSeqError(
        "simple_seq::erase(base_iterator, base_iterator)",
        "Passed iterators are out of bound or were passed in the wrong order");
  if (from == until) return from;
  const auto offset = std::distance(base_begin(), from);
  const auto stop = base_end();
  while (until != stop) *from++ = codon::base(*until++);
  const auto n_cdns = from._ptr - seq.data();
  const int n_rest = static_cast<int>(from._shift);
  if (n_rest) {
    while (from._ptr->length() > n_rest) from._ptr->pop();
  }
  seq.erase(seq.begin() + n_cdns + (n_rest ? 1 : 0), seq.end());
  return base_begin() + offset;
}

simple_seq simple_seq::subseq(const_base_iterator start, std::size_t n) const {
  return subseq(start, start + n);
}

simple_seq simple_seq::subseq(const_base_iterator start,
                              const_base_iterator stop) const {
  if (start < base_cbegin() || stop > base_cend() || start > stop)

    throw CodonSeqError(
        "simple_seq::subseq(base_iterator, base_iterator)",
        "Passed iterators are out of bound or were passed in the wrong order");
  simple_seq sub{
      static_cast<std::size_t>(std::distance(start._ptr, stop._ptr) + 1)};
  // split into separate loops for performance (untested) and alignment
  while (start._shift != ZERO && start != stop) {
    sub.push_back(*start++);
  }
  while (start._ptr != stop._ptr) {
    // using inner push_back to keep alignement which is also cheaper
    // incomplete codon does not invalidate seq invariant because it is the
    // first one
    sub.seq.push_back(*start._ptr++);
  }
  while (start != stop) {
    sub.push_back(*start++);
  }
  return sub;
}
