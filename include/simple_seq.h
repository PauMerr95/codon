#pragma once

#include <cstddef>
#include <iterator>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include "codon.h"
#include "seq_concepts.h"
#include "seqhelper.h"

namespace codon {

class simple_seq : public seq_helper<simple_seq> {
  friend struct seq_access;
  using helper = seq_helper<simple_seq>;

 public:
  template <bool>
  class basic_iterator;
  template <bool>
  class basic_base_iterator;
  using container = std::vector<Codon>;
  using value_type = Codon;
  using iterator = basic_iterator<false>;
  using const_iterator = basic_iterator<true>;
  using base_iterator = basic_base_iterator<false>;
  using const_base_iterator = basic_base_iterator<true>;

 private:
  container seq{};
  container& storage() { return seq; }
  const container& storage() const { return seq; }
  // void close_gap(iterator left, iterator right);

 public:
  using helper::back;
  using helper::capacity;
  using helper::empty;
  using helper::erase;
  using helper::flip;
  using helper::flip_inplace;
  using helper::front;
  using helper::insert;
  using helper::size;
  using helper::subseq;

  // Returns a codon iterator aimed at the first element
  iterator begin();
  // Returns a codon iterator aimed past the last element
  iterator end();
  // Returns a implicit const codon iterator aimed at the first element
  const_iterator begin() const;
  // Returns an implicit const codon iterator aimed past the last element
  const_iterator end() const;
  // Returns an explicit const codon iterator aimed at the first element
  const_iterator cbegin() const;
  // Returns an explicit const codon iterator aimed past the last element
  const_iterator cend() const;

  // Returns a base iterator aimed at the first element
  base_iterator base_begin();
  // Returns a base iterator aimed past the last element
  base_iterator base_end();
  // Returns an implicit const base iterator aimed at the first element
  const_base_iterator base_begin() const;
  // Returns an implicit const base iterator aimed past the last element
  const_base_iterator base_end() const;
  // Returns an explicit const base iterator aimed at the first element
  const_base_iterator base_cbegin() const;
  // Returns an explicit const base iterator aimed past the last element
  const_base_iterator base_cend() const;

  // CONSTRUCTOR

  simple_seq() = default;
  // simple_seq constructor from c-style string,
  // std::string and std::string_view.
  // Additional argument specifies the encoding format
  simple_seq(std::string_view input, IO_FORMAT = fna_DNA);
  simple_seq(const Codon& codon_copy) : seq{codon_copy} {}
  simple_seq(Codon&& codon_move) : seq{codon_move} {}

  // simple_seq constructor from a size.
  // Will initialise an empty sequence of the specified capacity with size yero.
  simple_seq(const std::size_t& capacity) { seq.reserve(capacity); }
  // Copy constructor
  simple_seq(const simple_seq* const other) : seq{other->seq} {};
  // Copy constructor
  simple_seq(const simple_seq&) = default;
  // Copy constructor
  simple_seq(simple_seq&&) noexcept = default;

  ~simple_seq() = default;

  simple_seq& operator=(const simple_seq& codon_copy) {
    this->seq = codon_copy.seq;
    return *this;
  };
  simple_seq& operator=(simple_seq&& codon_move) noexcept {
    this->seq = std::move(codon_move.seq);
    return *this;
  };

  // Returns the bases stored in the sequence in O(1)
  // Assumes that every Codon expect for the first and last Codon are full.
  // Assumes that there is not meta_codon / wildcards in the sequence
  [[nodiscard]] std::size_t constexpr length() const {
    switch (size()) {
      case 0:
        return 0;
      case 1:
        return front().length();
      default:
        return front().length() + back().length() + 3 * (size() - 2);
    }
  }

  // Return a string version of the sequence with additional formating options
  std::string to_string(IO_FORMAT fmt = fna_DNA,
                        std::string_view dlm = "") const;

  // Insert base at the specified position
  // Previous base and right-hand terminus is shifted right
  base_iterator insert(base_iterator it, base base);

  // Insert codon at the specified position
  // Previous codon and right-hand terminus is shifted right
  base_iterator insert(base_iterator it, Codon codon);

  // Insert sequence at the specified position
  // Previous codon and right-hand terminus is shifted right
  base_iterator insert(base_iterator it, const simple_seq& other);

  // insert(iterator it, T) imported from seq_helper

  // Appends a base to the end of the sequence
  void push_back(base base);
  // Appends a codon to the end of the sequence
  void push_back(Codon codon);
  // Appends a sequence to the end of the sequence
  void push_back(const simple_seq& seq);
  // Appends a sequence to the end of the sequence
  void push_back(simple_seq&& seq);

  // Removes a subsection of the sequence
  // Returns an base_iterator aimed right after the cut
  // Will throw if size exceeds available length
  base_iterator erase(base_iterator from, std::size_t size);
  // Removes a subsection of the sequence
  // Returns an base_iterator aimed right after the cut
  base_iterator erase(base_iterator from, base_iterator until);

  // Will remove the final Codon stored
  Codon pop_back();

  // Returns a subsequence by cutout size
  simple_seq subseq(const_base_iterator from, std::size_t size) const;
  // Returns a subsequence specified by a start and end iterator
  simple_seq subseq(const_base_iterator from, const_base_iterator until) const;

  // Copies and returns a left-shifted variant
  // Will be ignored if first Codon is full
  simple_seq lshift(std::size_t amount = 1);

  // Copies and returns a right-shifted variant
  simple_seq rshift(std::size_t amount = 1);

  // Left shift the sequence inplace
  // Will be ignored if first Codon is full
  void lshift_inplace(std::size_t amount = 1);

  // Right shift the sequence inplace
  void rshift_inplace(std::size_t amount = 1);

  // Copies and returns a reversed variant of the entire sequence
  //  - shallow (Codon Level)
  simple_seq reverse() const;

  // Copies and returns a reversed variant of the entire sequence
  //  - deep (Base Level)
  simple_seq deep_reverse() const;

  // Reverses the entire sequence inplace - shallow (Codon Level)
  void reverse_inplace();

  // Reverses the entire sequence inplace
  //  - deep (Base Level)
  void deep_reverse_inplace();

  // Copies and returns a reversed variant of the specified sequence
  //  - shallow (Codon Level)
  simple_seq reverse(const_iterator it_start, const_iterator it_end) const;

  // Copies and returns a reversed variant of the specified sequence
  //  - shallow (Base Level)
  simple_seq deep_reverse(const_base_iterator bIt_start,
                          const_base_iterator bIt_end) const;

  // Reverses the specified range of the sequence inplace
  //  - shallow (Codon Level)
  void reverse_inplace(iterator it_start, iterator it_end);

  // Reverses the specified range of the sequence inplace
  //  - shallow (Codon Level)
  void deep_reverse_inplace(base_iterator bIt_start, base_iterator it_end);

  // Copies and returns a variant sequence with the specified range flipped
  simple_seq flip(const_base_iterator start, const_base_iterator stop) const;

  // Flips the specified range of the sequence inplace
  void flip_inplace(base_iterator bIt_start, base_iterator bIt_end);

  // Iterator class for iterating over Codons in a simple_seq
  template <bool Const>
  class basic_iterator {
    friend class simple_seq;  // for iterator validation
    template <bool>
    friend class basic_iterator;  // Conversion iterator -> const_iterator
    template <bool>
    friend class basic_base_iterator;  // Conversion (const_)base_iterator <->
                                       // (const_)iterator

    using codon_t = std::conditional_t<Const, const Codon, Codon>;

    codon_t* _ptr{nullptr};

   public:
    using iterator_concept = std::contiguous_iterator_tag;
    using iterator_category = std::contiguous_iterator_tag;
    using difference_type = std::ptrdiff_t;
    using value_type = simple_seq::value_type;
    using pointer = codon_t*;
    using reference = codon_t&;

    basic_iterator() = default;
    explicit basic_iterator(codon_t* ptr) : _ptr{ptr} {}
    basic_iterator(const basic_iterator<!Const>& other)
      requires Const
        : _ptr{other._ptr} {}  // will drop shift information
    basic_iterator(const basic_base_iterator<Const>& other)
        : _ptr{other._ptr} {}  // will drop shift information

    reference operator*() const { return *_ptr; }
    pointer operator->() const { return _ptr; }
    reference operator[](difference_type n) const { return _ptr[n]; }

    basic_iterator& operator++() {
      ++_ptr;
      return *this;
    }
    basic_iterator operator++(int) {
      auto tmp = *this;
      ++_ptr;
      return tmp;
    }

    basic_iterator& operator--() {
      --_ptr;
      return *this;
    }
    basic_iterator operator--(int) {
      auto tmp = *this;
      --_ptr;
      return tmp;
    }

    basic_iterator& operator+=(difference_type n) {
      _ptr += n;
      return *this;
    }

    basic_iterator& operator-=(difference_type n) {
      _ptr -= n;
      return *this;
    }

    basic_iterator operator-(difference_type n) const {
      auto tmp = *this;
      tmp -= n;
      return tmp;
    }
    basic_iterator operator+(difference_type n) const {
      auto tmp = *this;
      tmp += n;
      return tmp;
    }

    friend basic_iterator operator+(difference_type n,
                                    const basic_iterator& it) {
      return {it + n};
    }
    difference_type operator-(const basic_iterator& other) const {
      return _ptr - other._ptr;
    }

    auto operator<=>(const basic_iterator& other) const {
      return (_ptr <=> other._ptr);
    }
    bool operator==(const basic_iterator& other) const {
      return (_ptr == other._ptr);
    }
  };  // class basic_iterator<bool Const>

  // Iterator class for iterating over Bases in a simple_seq
  // const version will derefence into copy of codon::base
  // mutable version will derefence into codon::base_ref
  template <bool Const>
  class basic_base_iterator {
    friend class simple_seq;
    template <bool>
    friend class basic_base_iterator;  // Conversion base_iterator ->
                                       // const_base_iterator
    template <bool>
    friend class basic_iterator;  // Conversion (const_)_iterator <->
                                  // (const_)base_iterator

   public:
    using codon_t = std::conditional_t<Const, const Codon, Codon>;
    using iterator_concept = std::random_access_iterator_tag;
    using iterator_category = std::random_access_iterator_tag;
    using difference_type = std::ptrdiff_t;
    using value_type = base;
    using reference = std::conditional_t<Const, base, base_ref>;

   private:
    codon_t* _ptr{nullptr};
    codon::shift _shift{codon::shift::ZERO};

   public:
    basic_base_iterator() = default;
    basic_base_iterator(codon_t* ptr, codon::shift s) : _ptr{ptr}, _shift{s} {}

    explicit basic_base_iterator(const basic_iterator<Const>& iter,
                                 codon::shift s = ZERO)
        : _ptr{iter._ptr}, _shift{s} {}  // conversion
    basic_base_iterator(const basic_iterator<!Const>& iter,
                        codon::shift s = ZERO)
      requires Const
        : _ptr{iter._ptr}, _shift{s} {}
    basic_base_iterator(const basic_base_iterator<!Const>& other)
      requires Const
        : _ptr{other._ptr}, _shift{other._shift} {}

    reference operator*() const {
      if constexpr (Const) {
        return _ptr->get_base(_shift);
      } else {
        return {&*_ptr, _shift};
      }
    }

    reference operator[](difference_type n) const { return *(*this + n); }

    basic_base_iterator& operator++() {
      if (++_shift == shift::ZERO) {
        ++_ptr;
      }
      return *this;
    }

    basic_base_iterator operator++(int) {
      basic_base_iterator tmp = *this;
      ++*this;
      return tmp;
    }
    basic_base_iterator& operator--() {
      if (_shift-- == shift::ZERO) {
        --_ptr;
      }
      return *this;
    }

    basic_base_iterator operator--(int) {
      basic_base_iterator tmp = *this;
      --*this;
      return tmp;
    }

    bool operator==(const basic_base_iterator& other) const {
      return (_ptr == other._ptr && _shift == other._shift);
    };
    auto operator<=>(const basic_base_iterator& other) const {
      if (_ptr == other._ptr) return _shift <=> other._shift;
      return _ptr <=> other._ptr;
    };

    basic_base_iterator& operator+=(difference_type n) {
      difference_type pos = static_cast<difference_type>(_shift) + n;
      difference_type q = pos / MAX_SHIFT;
      difference_type r = pos % MAX_SHIFT;
      if (r < 0) {
        r += MAX_SHIFT;
        q--;
      }
      _ptr += q;
      _shift = static_cast<shift>(r);
      return *this;
    }
    basic_base_iterator& operator-=(difference_type n) { return *this += -n; }
    basic_base_iterator operator-(difference_type n) const {
      auto tmp = *this;
      tmp -= n;
      return tmp;
    }
    basic_base_iterator operator+(difference_type n) const {
      auto tmp = *this;
      tmp += n;
      return tmp;
    }
    friend basic_base_iterator operator+(difference_type n,
                                         const basic_base_iterator& it) {
      return it + n;
    }
    difference_type operator-(const basic_base_iterator& other) const {
      return (_ptr - other._ptr) * static_cast<difference_type>(MAX_SHIFT) +
             static_cast<difference_type>(_shift) -
             static_cast<difference_type>(other._shift);
    }

    // Returns the pointer to the underlying codon.
    codon_t* get_ptr() const { return _ptr; }

    // Returns the shift of the base_iterator in the current codon
    codon::shift& get_shift() { return _shift; }
    // Returns the shift of the base_iterator in the current codon
    codon::shift get_shift() const { return _shift; }

  };  // class simple_seq::basic_base_iterator

  std::vector<Codon>::iterator vec_iter(const Codon* ptr) {
    return seq.begin() + (ptr - seq.data());
  }
  template <bool Const>
  std::vector<Codon>::iterator vec_iter(const basic_iterator<Const>& iter) {
    return seq.begin() + (iter._ptr - seq.data());
  }
  template <bool Const>
  std::vector<Codon>::iterator vec_iter(
      const basic_base_iterator<Const>& base_iter) {
    return vec_iter(base_iter._ptr);
  }

  std::vector<Codon>::const_iterator vec_const_iter(const Codon* ptr) const {
    return seq.cbegin() + (ptr - seq.data());
  }
  template <bool Const>
  std::vector<Codon>::const_iterator vec_const_iter(
      const basic_iterator<Const>& iter) const {
    return seq.cbegin() + (iter._ptr - seq.data());
  }
  template <bool Const>
  std::vector<Codon>::const_iterator vec_const_iter(
      const basic_base_iterator<Const>& base_iter) const {
    return vec_const_iter(base_iter._ptr);
  }

  // Returns an range over the bases in the sequence
  auto bases() { return std::ranges::subrange(base_begin(), base_end()); }

  // Returns an const_range over the bases in the sequence
  auto bases() const {
    return std::ranges::subrange(base_cbegin(), base_cend());
  }
};  // class simple_seq

static_assert(SeqVec<simple_seq>,
              "simple_seq does not satisfy neccessary constraints");

}  // namespace codon
