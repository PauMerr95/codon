#include <cstdlib>
#include <exception>
#include <format>
#include <iterator>

#include <algorithm>
#include <cstddef>
#include <queue>
#include <string_view>
#include <utility>
#include <vector>
#include <limits>

#include "seq.h"
#include "cdn_errors.h"
#include "codon.h"

using namespace codon;
constexpr inline std::size_t max_uLL{std::numeric_limits<std::size_t>::max()};

// ITERATORS

// DEFAULT Iterators

Seq::iterator Seq::begin() {return iterator(seq.data());}
Seq::iterator Seq::end() {return iterator(seq.data() + seq.size());}
Seq::const_iterator Seq::begin() const {return cbegin();}
Seq::const_iterator Seq::end() const {return cend();}
Seq::const_iterator Seq::cbegin() const {return const_iterator(seq.data());}
Seq::const_iterator Seq::cend() const {return const_iterator(seq.data() + seq.size());}

Seq::base_iterator Seq::base_begin() {return {seq.data(), shift::ZERO};}
Seq::base_iterator Seq::base_end() {
  if (!seq.empty()) {
    if (seq.back().is_full())
      return {seq.data() + seq.size(), shift::ZERO};
    return {&back(), static_cast<shift>(back().length())};
  }
  return {};
}
Seq::const_base_iterator Seq::base_begin() const {return base_cbegin();}
Seq::const_base_iterator Seq::base_end() const{ return base_cend(); };
Seq::const_base_iterator Seq::base_cbegin() const {return {seq.data(), shift::ZERO};}
Seq::const_base_iterator Seq::base_cend() const {
  if (!seq.empty()) {
    if (seq.back().is_full())
      return {seq.data() + seq.size(), shift::ZERO};
    return {&back(), static_cast<shift>(back().length())};
  }
  return {};
}

// WILD Iterators

Seq::wild_iterator Seq::wild_begin() {
  if (!seq.empty() && seq.front().is_meta())
    return Seq::wild_iterator{(seq.data() + 1), seq.data()};
  return Seq::wild_iterator{(seq.data())};
}
Seq::wild_const_iterator Seq::wild_begin() const {
  if (!seq.empty() && seq.front().is_meta())
    return Seq::wild_const_iterator{(seq.data() + 1), seq.data()};
  return Seq::wild_const_iterator{(seq.data())};
}
Seq::wild_iterator Seq::wild_end() {
  Codon* end{seq.data() + seq.size()};
  return wild_iterator{end, end-1};
}
Seq::wild_const_iterator Seq::wild_end() const {
  const Codon* end{seq.data() + seq.size()};
  return wild_const_iterator{end, end-1};
}
Seq::wild_const_iterator Seq::wild_cbegin() const {
  if (!seq.empty() && seq.front().is_meta())
    return Seq::wild_const_iterator{(seq.data() + 1), seq.data()};
  return Seq::wild_const_iterator{seq.data()};
}
Seq::wild_const_iterator Seq::wild_cend() const {
  const Codon* end{seq.data() + seq.size()};
  return wild_const_iterator{end, end-1};
}

Seq::wild_base_iterator Seq::wild_base_begin() {
  if (seq.empty() || front().is_meta())
    return wild_base_iterator{seq.data()+1, seq.data(), shift::ZERO};
  return wild_base_iterator{seq.data(), nullptr, shift::ZERO};
}
Seq::wild_const_base_iterator Seq::wild_base_begin() const {
  if (seq.empty() || front().is_meta())
    return wild_const_base_iterator{seq.data()+1, seq.data(), shift::ZERO};
  return wild_const_base_iterator{seq.data(), nullptr, shift::ZERO};
}

Seq::wild_base_iterator Seq::wild_base_end() {
  Codon* end{seq.data() + seq.size()};
  if(seq.empty() || back().is_full())
    return wild_base_iterator{end, end-1, shift::ZERO};
  return wild_base_iterator{end-1, end-2, static_cast<shift>(back().length())};
}
Seq::wild_const_base_iterator Seq::wild_base_end() const {
  const Codon* end{seq.data() + seq.size()};
  if(seq.empty() || back().is_full())
    return wild_const_base_iterator{end, end-1, shift::ZERO};
  return wild_const_base_iterator{end-1, end-2, static_cast<shift>(back().length())};
}
Seq::wild_const_base_iterator Seq::wild_base_cbegin() const {
  if (seq.empty() || front().is_meta())
    return wild_const_base_iterator{seq.data()+1, seq.data(), shift::ZERO};
  return wild_const_base_iterator{seq.data(), nullptr, shift::ZERO};
}
Seq::wild_const_base_iterator Seq::wild_base_cend() const {
  const Codon* end{seq.data() + seq.size()};
  if(seq.empty() || back().is_full())
    return wild_const_base_iterator{end, end-1, shift::ZERO};
  return wild_const_base_iterator{end-1, end-2, static_cast<shift>(back().length())};
}


// CONSTRUCTOR

Seq::Seq(std::string_view input, IO_FORMAT fmt) {
  if (fmt == fna_DNA) {
    int remainder_size = input.length() % 3;
    bool all_codons_full{remainder_size == 0};

    this->seq.reserve(static_cast<std::size_t>(
        (all_codons_full) ? static_cast<int>(input.length() / 3) * 1.2
                          : (static_cast<int>(input.length() / 3) + 1) * 1.2));

    for (int i = 0; i < input.length() / 3; i++) {
      std::string_view substring{input.substr(i * 3, 3)};
      this->seq.emplace_back(Codon(substring));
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
  throw CodonSeqError("Seq::Seq(string_view, IO_FORMAT)",
                      std::format(
                        "Codon constructor expected IO_FORMAT::fna_DNA"
                        " or IO_FORMAT::cdn_ASCII, but received '{}'",
                        enum_to_strv(fmt)));
}

Seq::Seq(const std::size_t& size) { this->seq.reserve(size); }

Seq::Seq(const Codon& codon_copy) {
  this->seq.push_back(codon_copy);
}

Seq::Seq(Codon&& codon_move) {
  this->seq.emplace_back(std::move(codon_move));
}

std::string codon::Seq::to_string(IO_FORMAT fmt, std::string_view dlm) const {
  int len_dml = dlm.size();
  std::string out;
  std::string delimiter(dlm);
  out.reserve(this->length()*static_cast<std::size_t>(3+len_dml));
  for (const Codon& cdn : this->seq)
    out += (cdn.to_string(fmt) + delimiter);
  if (len_dml > 0)
    out.erase(out.end()-len_dml, out.end());
  out.shrink_to_fit();
  return out;
}

// Shifts the alignment of the sequence by specified amount % 3 to the left.
// Underlying operations can throw if sequence is 'gappy'
void codon::Seq::lshift_inplace(std::size_t amount) {
  if (this->seq.empty()) {
    throw CodonSeqError("Seq::lshift_inplace(size_t)",
                        "Sequence is empty and cannot be shifted.");
  }
  int n = static_cast<int>(amount % 3);
  if (!n) return;
  if (this->front().is_full() || this->front().length() + n > 3) {
    throw CodonSeqError("Seq::lshift_inplace(size_t)",
                        "Operation exceeds available space in first element.");
  }
  base hopping_base;
  while (n-- > 0) {
    hopping_base = this->seq.back().pop(shift::ZERO);
    auto begin = this->seq.rbegin() + 1;
    auto final = this->seq.rend()   - 1;
    std::for_each(begin, final, [&hopping_base](Codon& cdn){
          hopping_base = cdn.squeeze_right(hopping_base);
        });
    this->front().insert_right(hopping_base);
    if (this->back().is_empty()) this->seq.pop_back();
  }
}

// Shifts the alignment of the sequence by specified amount % 3 to the right.
// Underlying operations can throw if sequence is 'gappy'
void codon::Seq::rshift_inplace(std::size_t amount) {
  if (this->seq.empty()) {
    throw CodonSeqError("Seq::rshift_inplace(size_t)",
                        "Sequence is empty and cannot be shifted.");
  }
  int n = static_cast<int>(amount % 3);
  if (!n) return;
  base hopping_base;
  while (n-- > 0) {
    hopping_base = this->front().pop();
    auto begin = this->seq.begin() + 1;
    auto final = this->seq.end()   - 1;
    std::for_each(begin, final, [&hopping_base](Codon& cdn){
          hopping_base = cdn.squeeze_left(hopping_base);
        });
    if (final->is_full()) {
      hopping_base = final->squeeze_left(hopping_base);
      this->seq.emplace_back(Codon(hopping_base));
    } else {
      final->insert_left(hopping_base);
    }
    if(this->front().is_empty()) this->seq.erase(this->seq.begin());
  }
}

// Returns a shifted copy of the sequence,
// which will be shifted by specified amount % 3 to the left.
// Underlying operations can throw if sequence is 'gappy'
codon::Seq codon::Seq::lshift(std::size_t amount) {
  codon::Seq tmp = this;
  tmp.lshift_inplace(amount);
  return tmp;
}

// Returns a shifted copy of the sequence,
// which will be shifted by specified amount % 3 to the left.
// Underlying operations can throw if sequence is 'gappy'
codon::Seq codon::Seq::rshift(std::size_t amount) {
  codon::Seq tmp = this;
  tmp.rshift_inplace(amount);
  return tmp;
}

codon::Seq Seq::reverse() const {
  Seq tmp{this};
  tmp.reverse_inplace();
  return tmp;
}
codon::Seq Seq::deep_reverse() const {
  Seq tmp{this};
  tmp.deep_reverse_inplace();
  return tmp;
}
void Seq::reverse_inplace() {
  this->reverse_inplace(begin(), end());
}
void Seq::deep_reverse_inplace() {
  this->deep_reverse_inplace(base_begin(), base_end());
}

Seq Seq::reverse(Seq::const_iterator it_start,
                 Seq::const_iterator it_end) const {
  Seq tmp{this};
  auto tmp_start = std::next(tmp.begin(), std::distance(cbegin(), it_start));
  auto tmp_end   = std::next(tmp.begin(), std::distance(cbegin(), it_end));
  tmp.reverse_inplace(tmp_start, tmp_end);
  return tmp;
}

Seq Seq::deep_reverse(Seq::const_base_iterator bIt_start,
                      Seq::const_base_iterator bIt_end) const {
  Seq tmp{this};
  auto tmp_start = std::next(
      tmp.base_begin(), std::distance(base_begin(), bIt_start));
  auto tmp_end   = std::next(
      tmp.base_begin(), std::distance(base_begin(), bIt_end));
  tmp.deep_reverse_inplace(tmp_start, tmp_end);
  return tmp;
}

void Seq::reverse_inplace(Seq::iterator it_start,
                          Seq::iterator it_end) {
  if (it_start < this->begin() || it_end > this->end()) {
    throw CodonSeqError("Seq::reverse_inplace(iterator, iterator)",
                        "Passed iterators are out of bound and exceed sequence.");
  }
  if (it_start > it_end) {
    throw CodonSeqError("Seq::reverse_inplace(iterator, iterator)",
                        "Iterators are passed in wrong order: it_start > it_end.");
  }
  if (!std::prev(it_end)->is_full() && it_start != this->begin()) {
    throw CodonSeqError("Seq::reverse_inplace(iterator, iterator)",
                        std::format("The final codon is incomplete and cannot be swapped "
                        "with the specified start without creating a gap and violating "
                        "Seq invariant:\n'All Codons except for first and last are full'\n\n"
                        "======={}====//===={}\n"
                        "~~~~~~~^^^~~~~~~~~~~{}",
                        it_start->to_strv(), std::prev(it_end)->to_strv(),
                        std::string(std::prev(it_end)->length(), '^')));
  }
  std::ranges::reverse(it_start, it_end);
}

void Seq::deep_reverse_inplace(codon::Seq::base_iterator bIt_start,
                               codon::Seq::base_iterator bIt_end) {
  if (bIt_start < this->base_begin() || bIt_end > this->base_end()) {
    throw CodonSeqError("Seq::deep_reverse_inplace(base_iterator, base_iterator)",
                        "Passed iterators are out of bound and exceed sequence.");
  }
  if (bIt_start > bIt_end) {
    throw CodonSeqError("Seq::deep_reverse_inplace(base_iterator, base_iterator)",
                        "Iterators are passed in wrong order: it_start > it_end.");
  }
  std::ranges::reverse(bIt_start, bIt_end);
}


// Returns a flipped copy of the sequence.
codon::Seq codon::Seq::flip() const {
  Seq tmp{this};
  tmp.flip_inplace();
  return tmp;
}

// Returns a copy of the sequence with [it_start, it_end) flipped.
codon::Seq codon::Seq::flip(Seq::const_iterator it_start, Seq::const_iterator it_end) const {
  Seq tmp{this};
  auto tmp_start = std::next(tmp.begin(), std::distance(cbegin(), it_start));
  auto tmp_end   = std::next(tmp.begin(), std::distance(cbegin(), it_end));
  tmp.flip_inplace(tmp_start, tmp_end);
  return tmp;
}

//Copies and returns a variant sequence with the specified range flipped
codon::Seq codon::Seq::flip(codon::Seq::const_base_iterator bIt_start,
                            codon::Seq::const_base_iterator bIt_end) const {
  Seq tmp{this};
  auto tmp_start = std::next(tmp.base_begin(), std::distance(base_cbegin(), bIt_start));
  auto tmp_end   = std::next(tmp.base_begin(), std::distance(base_cbegin(), bIt_end));
  tmp.flip_inplace(tmp_start, tmp_end);
  return tmp;
}

// Flips the sequence
void codon::Seq::flip_inplace() {
  this->flip_inplace(this->begin(), this->end());
}

// Flips the subsequence specified by [it_start, it_end)
void codon::Seq::flip_inplace(Seq::iterator it_start, Seq::iterator it_end) {
  std::ranges::for_each(
      it_start,
      it_end,
      [](Codon& cdn){cdn.flip_inplace();}
  );
}

//Flips the specified range of the sequence inplace
void codon::Seq::flip_inplace(codon::Seq::base_iterator bIt_start,
                              codon::Seq::base_iterator bIt_end) {
  //Not using std::ranges::transform(start, end, complement) because it would add read write overhead
  //Not using std::ranges::for_each(start, end, [](auto&&) -> void because thats a hack
  for (auto it = bIt_start; bIt_start != bIt_end; ++bIt_start) {
    (*bIt_start).flip();
  }
}

// Inserts a base at the specified location
// Expensive operation
// WARNING: Does not handle wild sequences at the moment
void codon::Seq::insert_base(codon::Seq::base_iterator it, codon::base base){
  try {
    codon::Codon& insert_loc = *it.get_ptr();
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
      return;
    }
    std::ranges::for_each(std::vector<codon::Codon>::iterator(it.get_ptr()),
                          this->seq.end() - 1,
                          [&base](codon::Codon& cdn) {
                            base = cdn.squeeze_left(base);
                          });
    if (!this->back().is_full()) {
      this->back().insert_left(base);
    } else {
      base = this->back().squeeze_left(base);
      this->seq.emplace_back(codon::Codon(base));
    }
  } catch (const std::exception& err) {
    throw CodonSeqError("Seq::insert_base(base_iterator, base)",
                        std::format(
                          "Exception caught during execution:\n"
                          "Iterator: {{{}, {}}}\n"
                          "Target:   {{{}, {}}}\n"
                          "Insert:   '{}'\n"
                          "Original Message:\n{}",
                          static_cast<std::ptrdiff_t>(it.get_ptr() - this->seq.data()),
                          static_cast<int>(it.get_shift()),
                          it.get_ptr()->to_strv(), it.get_ptr()->to_strv(cdn_BIN),
                          codon::enum_to_strv(base, NRML),
                          err.what()));
  }
}

// Inserts a base at the specified location using a base_iterator.
// Allows for the insertion in the middle or end of a codon.
// Expensive operation
// WARNING: Does not handle wild sequences at the moment
void Seq::insert_codon(codon::Seq::base_iterator it,
                       codon::Codon codon) {
  try {
    // Equivalent to insert_codon with iterator
    if (it.get_shift() == shift::ZERO) {
      this->insert_codon(codon::Seq::iterator(it.get_ptr()), codon);
      return;
    }
    std::queue<codon::base> base_buffer{};
    while (!codon.is_empty()) {
      base_buffer.emplace(codon.pop(shift::ZERO));
    }
    while (it != this->base_end()) {
      base_buffer.emplace(codon::base(*it));
      *it = base_buffer.front();
      base_buffer.pop();
      ++it;
    }
    while (!base_buffer.empty()) {
      this->push_back(base_buffer.front());
      base_buffer.pop();
    }
  } catch (const std::exception& err) {
    throw CodonSeqError("Seq::insert_codon(base_iterator, codon)",
                        std::format(
                          "Exception caught during execution:\n"
                          "Iterator: {{{}, {}}}\n"
                          "Target:   {{{}, {}}}\n"
                          "Insert:   '{}'\n"
                          "Original Message:\n{}",
                          static_cast<std::ptrdiff_t>(it.get_ptr() - this->seq.data()),
                          static_cast<int>(it.get_shift()),
                          it.get_ptr()->to_strv(), it.get_ptr()->to_strv(cdn_BIN),
                          codon.to_strv(),
                          err.what()));
  }
}

// Inserts a codon at the specified location using a iterator.
// Expensive operation
// WARNING: Does not handle wild sequences at the moment
void Seq::insert_codon(codon::Seq::iterator it,
                       codon::Codon codon) {
  while (it != this->end()) {
    while (!it->is_empty() && !codon.is_full()) {
      codon.insert_right(it->pop(shift::ZERO));
    }
    std::swap(*it++, codon);
  }
  if (!codon.is_empty()) {
    this->push_back(codon);
  }
}

// WARNING: Does not handle wild sequences at the moment
void Seq::insert_seq(codon::Seq::iterator it, const codon::Seq& other) {
  if (!other.size())
    throw CodonSeqError("Seq::insert_seq(iterator, Seq)",
                        "Invalid Input: Insert is empty.");
  this->seq.reserve(this->size() + other.size());
  //switching to vector iterators
  auto it_low = this->seq.insert(it.to_vec_const_iter(), other.seq.begin(), other.seq.end());
  auto it_high = it_low + other.size();
  it_low = it_high - 1;

  //necessary clean up if right anneal is not clean
  if (!other.seq.back().is_full()) {
    while (it_high != this->seq.end()) {
      while (!it_low->is_full() && !it_high->is_empty()) {
        it_low->insert_right(it_high->pop(shift::ZERO));
      }
      it_low++;
      it_high++;
    }
    if (this->back().is_empty()) this->seq.pop_back();
  }
}

// WARNING: Does not handle wild sequences at the moment
void Seq::insert_seq(codon::Seq::base_iterator bIt, const codon::Seq& other) {
  if (!other.size())
    throw CodonSeqError("Seq::insert_seq(base_iterator, Seq)",
                        "Invalid Input: Insert is empty.");
  this->seq.reserve(this->size() + other.size() + 2);
  // + 2 added as buffer to account for funky insert anneal combination

  std::queue<codon::base> anneal_buffer{};
  int shift_insert = static_cast<int>(bIt.get_shift());
  codon::Codon& insert_locus = *bIt.get_ptr();
  int n_removal = insert_locus.length() - shift_insert;
  while (n_removal--) anneal_buffer.push(insert_locus.pop());
  //switching to vector iterators
  codon::Seq::iterator cdn_it{bIt.get_ptr()};
  auto it_high = this->seq.insert(cdn_it.to_vec_const_iter() + 1,
                                           other.seq.begin(),
                                           other.seq.end());
  //it_low and it_high is a sliding window
  auto it_low = it_high - 1;
  auto iter_anneal_right = it_high + other.size();
  while (it_high != iter_anneal_right) {
    while (!it_low->is_full()) {
      if (it_high->is_empty()) {
        it_high++;
        continue;
      }
      it_low->insert_right(it_high->pop(shift::ZERO));
    }
  it_low++;
  it_high++;
  }
  //after reaching the end of the insert anneal buffer is priorities for filling
  while (!anneal_buffer.empty()) {
    if (!it_high->is_full()) {
      //insert in end of insert
      it_high->insert_right(anneal_buffer.front());
      anneal_buffer.pop();
    } else {
      codon::Seq::base_iterator bIt_right_anneal{&*it_high, codon::shift::ZERO};
      this->insert_base(bIt_right_anneal, anneal_buffer.front());
      anneal_buffer.pop();
    }
  }
  if (!it_low->is_full()
  || (!it_high->is_full() && iter_anneal_right != this->seq.end() - 1)) {
    while (it_high != this->seq.end() && it_low != it_high) {
      while (!it_low->is_full()) {
        if (it_high->is_empty()) {
          it_high++;
          break;
        }
        it_low->insert_right(it_high->pop(shift::ZERO));
      }
      it_low++;
    }
  }
  // TODO: Verify if this is necessary!
  this->seq.erase(std::remove_if(
        this->seq.begin(),
        this->seq.end(),
        [](const codon::Codon& cdn) {return cdn.is_empty();}),
      this->seq.end());
}

void Seq::push_back(base base) {
  if (!size() || back().is_full()) {
    seq.emplace_back(codon::Codon(base));
  } else {
    back().insert_right(base);
  }
}

void Seq::push_back(Codon codon) {
  if (!this->size() || this->back().is_full()) {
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

// WARNING: Does not handle wild sequences at the moment
void Seq::push_back(Seq sequence) {
  if (this->seq.empty()) {
    for (Codon& curr_codon : sequence.seq) {
      this->seq.emplace_back(std::move(curr_codon));
    }
    return;
  }

  if (!sequence.size())
    throw CodonSeqError("Seq::push_back(Seq)",
                        "Invalid Input: Sequence is empty.\n"
                        "Operation is disallowed because it would increase risk to invalidate "
                        "Seq invariant:\n'All Codons except for first and last are full'");

  this->seq.reserve(this->size() + sequence.size());
  std::ranges::for_each(sequence, [&](const Codon& cdn){
      this->push_back(cdn);
  });
}

// WARNING: Does not handle wild sequences at the moment
base Seq::pop_base(base_iterator b_it) {
  base popped_base = b_it.get_ptr()->pop(b_it.get_shift());
  auto cdn_it_pop = Seq::iterator(b_it.get_ptr());
  auto cdn_it_end = this->end() - 1;
  base hopping_base = this->back().pop(shift::ZERO);
  while (--cdn_it_end != cdn_it_pop) {
    hopping_base = cdn_it_end->squeeze_right(hopping_base);
  }
  cdn_it_pop->insert_right(hopping_base);
  if (this->back().is_empty()) this->seq.pop_back();
  return popped_base;
}


// WARNING: Does not handle wild sequences at the moment
Codon Seq::pop_codon(base_iterator b_it, int size_cut) {
  if (size_cut > 3 || size_cut < 1)
    throw CodonSeqError("Seq::pop_codon(base_iterator, int)",
                        std::format(
                          "Expected size_cut between 1-3 but received '{}'", size_cut));
  if (std::distance(b_it, this->base_end()) < size_cut)
    throw CodonSeqError("Seq::pop_codon(base_iterator, int)",
                        std::format(
                          "The specified size_cut of '{}' cannot be satisfied "
                          "becauce base_iterator is too close to sequence end.\n"
                          "Maximum cutout possible at location is '{}'.",
                          size_cut, std::distance(b_it, this->base_end())));

  Codon popped_codon{};
  codon::Codon& left_cdn = *b_it.get_ptr();
  codon::Codon& right_cdn = *(b_it.get_ptr() + 1);
  int rm_n_left = left_cdn.length() - static_cast<int>(b_it.get_shift());
  int rm_n_right = size_cut - rm_n_left;

  while(rm_n_left-- > 0) popped_codon.insert_right(left_cdn.pop());
  while(rm_n_right-- > 0) popped_codon.insert_right(right_cdn.pop(codon::shift::ZERO));

  auto cdn_it_left  = std::vector<codon::Codon>::iterator(b_it.get_ptr());
  auto cdn_it_right = std::next(cdn_it_left);

  while (cdn_it_right != this->seq.end()) {
    if (cdn_it_left->is_empty()) {
      cdn_it_right = this->seq.erase(cdn_it_left);
      cdn_it_left = std::prev(cdn_it_right);
      if (cdn_it_left->is_full()
          && (cdn_it_right->is_full()
              || cdn_it_right == std::prev(this->seq.end()))) {
        break;  // if end conditions are satisfied by the deletion
      }
      continue; // closing annealing gap further
    }
    while (!cdn_it_left->is_full() && !cdn_it_right->is_empty()) {
      cdn_it_left->insert_right(cdn_it_right->pop(shift::ZERO));
    }
    if (!cdn_it_left->is_full() && cdn_it_right->is_empty()) {
      ++cdn_it_right;
    } else {
      ++cdn_it_left;
      ++cdn_it_right;
    }
  }
  if (this->back().is_empty()) this->seq.pop_back(); // failsafe
  return popped_codon;
}

// WARNING: Does not handle wild sequences at the moment
codon::Codon Seq::pop_codon(codon::Seq::iterator it) {
  Codon popped_codon{*it};
  this->seq.erase(it.to_vec_iter());
  return popped_codon;
}

// WARNING: Does not handle wild sequences at the moment
codon::Seq Seq::pop_seq(codon::Seq::iterator it_start, std::ptrdiff_t size_cut_bp) {
  return this->pop_seq(it_start, it_start + size_cut_bp);
}
// WARNING: Does not handle wild sequences at the moment
codon::Seq Seq::pop_seq(codon::Seq::base_iterator bIt_start, std::ptrdiff_t size_cut_bp) {
  return this->pop_seq(bIt_start, bIt_start + size_cut_bp);
}

// WARNING: Does not handle wild sequences at the moment
codon::Seq Seq::pop_seq(codon::Seq::iterator it_start, codon::Seq::iterator it_end) {
  //TODO: Improve performance by making this one pass:
  Seq popped_seq = this->subseq(it_start, it_end);
  this->seq.erase(it_start.to_vec_const_iter(), it_end.to_vec_const_iter());
  return popped_seq;
}

// WARNING: Does not handle wild sequences at the moment
codon::Seq Seq::pop_seq(codon::Seq::base_iterator bIt_start, codon::Seq::base_iterator bIt_end) {
  //TODO: Improve performance by making this one pass:
  Seq popped_seq = this->subseq(bIt_start, bIt_end);

  Codon& cdn_start = *bIt_start.get_ptr();
  Codon& cdn_end   = *bIt_end.get_ptr();

  int delete_at_begin = cdn_start.length() - static_cast<int>(bIt_start.get_shift());
  int delete_at_end   = static_cast<int>(bIt_end.get_shift());

  while (delete_at_begin--) {cdn_start.pop(shift::MAX_SHIFT);}
  while (delete_at_end--) {cdn_end.pop(shift::ZERO);}

  auto cdn_it_right = this->seq.erase(std::next(bIt_start.to_vec_const_iter()),
                                        bIt_end.to_vec_const_iter());
  auto cdn_it_left = std::prev(cdn_it_right);

  while (cdn_it_right != this->seq.end()) {
    if (cdn_it_left->is_empty()) {
      cdn_it_right = this->seq.erase(cdn_it_left);
      cdn_it_left = std::prev(cdn_it_right);
      if (cdn_it_left->is_full()
          && (cdn_it_right->is_full()
              || cdn_it_right == std::prev(this->seq.end()))) {
        break;  // if end conditions are satisfied by the deletion
      }
      continue; // closing annealing gap further
    }
    while (!cdn_it_left->is_full() && !cdn_it_right->is_empty()) {
      cdn_it_left->insert_right(cdn_it_right->pop(shift::ZERO));
    }
    if (!cdn_it_left->is_full() && cdn_it_right->is_empty()) {
      ++cdn_it_right;
    } else {
      ++cdn_it_left;
      ++cdn_it_right;
    }
  }
  if (this->back().is_empty()) this->seq.pop_back(); // failsafe
  return popped_seq;
}

// WARNING: Does not handle wild sequences at the moment
codon::Seq Seq::subseq(codon::Seq::iterator it_start,
                       codon::Seq::iterator it_end) const {
  Seq subsequence(it_end - it_start - 1);
  auto inserter = std::back_inserter(subsequence);
  std::ranges::copy(it_start, it_end, inserter);
  return subsequence;
}

// WARNING: Does not handle wild sequences at the moment
codon::Seq Seq::subseq(codon::Seq::const_base_iterator bIt_start,
                       codon::Seq::const_base_iterator bIt_end) const {
  Seq subsequence((bIt_end - bIt_start)/ 3);
  auto inserter = std::back_inserter(subsequence);
  std::ranges::copy(bIt_start, bIt_end, inserter);
  return subsequence;
}

