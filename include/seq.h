#pragma once

#include <cstddef>
#include <iterator>
#include <numeric>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include "codon.h"
#include "temple.h"


#if defined (_MSC_VER)
  #define NO_UNIQUE_ADDRESS [[msvc::no_unique_address]]
# else
  #define NO_UNIQUE_ADDRESS [[no_unique_address]]
#endif

namespace codon {

class Seq {
  std::vector<codon::Codon> seq;

 public:
  template<bool Const, bool Wild> class basic_iterator;
  template<bool Const, bool Wild> class basic_base_iterator;
  using iterator            = basic_iterator<false, false>;
  using const_iterator      = basic_iterator<true, false>;
  using base_iterator       = basic_base_iterator<false, false>;
  using const_base_iterator = basic_base_iterator<true, false>;

  using wild_iterator            = basic_iterator<false, true>;
  using wild_const_iterator      = basic_iterator<true, true>;
  using wild_base_iterator       = basic_base_iterator<false, true>;
  using wild_const_base_iterator = basic_base_iterator<true, true>;
  using value_type = Codon;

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

  // Returns a wildcard-aware codon iterator aimed at the first element
  wild_iterator wild_begin();
  // Returns a wildcard-awarecodon iterator aimed past the last element
  wild_iterator wild_end();
  // Returns a wildcard-aware implicit const codon iterator aimed at the first element
  wild_const_iterator wild_begin() const;
  // Returns a wildcard-aware implicit const codon iterator aimed past the last element
  wild_const_iterator wild_end() const;
  // Returns an explicit wildcard-aware const codon iterator aimed at the first element
  wild_const_iterator wild_cbegin() const;
  // Returns an explicit wildcard-aware const codon iterator aimed past the last element
  wild_const_iterator wild_cend() const;

  // Returns a wildcard-aware base iterator aimed at the first element
  wild_base_iterator wild_base_begin();
  // Returns a wildcard-aware base iterator aimed past the last element
  wild_base_iterator wild_base_end();
  // Returns an wildcard-aware implicit const base iterator aimed at the first element
  wild_const_base_iterator wild_base_begin() const;
  // Returns a wildcard-aware implicit const base iterator aimed past the last element
  wild_const_base_iterator wild_base_end() const;
  // Returns an explicit wildcard-aware const base iterator aimed at the first element
  wild_const_base_iterator wild_base_cbegin() const;
  // Returns an explicit wildcard-aware const base iterator aimed past the last element
  wild_const_base_iterator wild_base_cend() const;

  //Returns an range over the bases in the sequence
  auto bases() { return std::ranges::subrange(base_begin(), base_end());}

  //Returns an wild conscious range over the bases in the sequence
  auto wild_bases() { return std::ranges::subrange(wild_base_begin(), wild_base_end());}

  //Returns an const_range over the bases in the sequence
  auto bases() const { return std::ranges::subrange(base_cbegin(), base_cend());}

  //Returns an wild conscious range over the bases in the sequence
  auto wild_bases() const { return std::ranges::subrange(wild_base_begin(), wild_base_end());}

  //CONSTRUCTOR

  // Seq constructor from c-style string,
  // std::string and std::string_view.
  // Additional argument specifies the encoding format
  Seq(std::string_view input, IO_FORMAT = fna_DNA);
  Seq(const codon::Codon& codon_copy);
  Seq(codon::Codon&& codon_move);
  // Seq constructor from a size.
  // Will initialise an empty sequence of the specified capacity with size yero.
  Seq(const std::size_t& capacity);
  // Copy constructor
  // Seq copy{cptr_to_seq};
  Seq(const codon::Seq* const other): seq{other->seq} {};
  // Copy constructor
  // Seq copy{seq};
  Seq(const codon::Seq&) = default;
  // Copy constructor
  // Seq copy = std::move(seq);
  Seq(codon::Seq&&) noexcept = default;

  ~Seq() = default;

  codon::Seq operator=(const codon::Seq& codon_copy) {
    this->seq = codon_copy.seq;
    return *this;
  };
  codon::Seq operator=(codon::Seq&& codon_move) noexcept {
    this->seq = std::move(codon_move.seq);
    return *this;
  };

  bool operator==(const codon::Seq& other) const {
    return this->seq == other.seq;
  };


  constexpr const codon::Codon& operator[](std::size_t n) const { return this->seq[n];}
  constexpr codon::Codon& operator[](std::size_t n) { return this->seq[n];}

  // Returns the size of the underlying vector storing the sequence
  // Equivalent to the amount of stored codons
  constexpr std::size_t size() const { return this->seq.size();}

  // Returns the capacity of the underlying vector storing the sequence
  constexpr std::size_t capacity() const { return this->seq.capacity();}

  // Return a string version of the sequence with additional formating options
  std::string to_string(IO_FORMAT fmt = fna_DNA, std::string_view dlm = "") const;

  // Returns the bases stored in the sequence in O(1)
  // Assumes that every Codon expect for the first and last Codon are full.
  // Assumes that there is not meta_codon / wildcards in the sequence
  constexpr std::size_t length() const;

  // Returns a const reference to the last codon stored
  constexpr const codon::Codon& back() const { return this->seq[size() - 1];}
  // Returns a mutable reference to the last codon stored
  constexpr codon::Codon& back() { return this->seq[size() - 1];}

  // Returns a const reference to the first codon stored
  constexpr const codon::Codon& front() const { return *this->seq.data();}
  // Returns a mutable reference to the first codon stored
  constexpr codon::Codon& front() { return *this->seq.data();}

  // Returns the bases stored in the sequence in O(n)
  // Will also work on wild sequences
  constexpr std::size_t trulength() const {
    return std::accumulate(seq.begin(), seq.end(), std::size_t{0},
        [](std::size_t acc, const codon::Codon& cdn){ return acc + cdn.length();}
        );
  }

  // Insert base at the specified position
  // Previous base and right-hand terminus is shifted right
  // WARNING: Does not handle wild sequences at the moment
  void insert_base(codon::Seq::base_iterator it, codon::base base);

  // Insert codon at the specified position
  // Previous codon and right-hand terminus is shifted right
  // WARNING: Does not handle wild sequences at the moment
  void insert_codon(codon::Seq::iterator it, codon::Codon codon);
  void insert_codon(codon::Seq::base_iterator it, codon::Codon codon);

  // Insert sequence at the specified position
  // Previous codon and right-hand terminus is shifted right
  // WARNING: Does not handle wild sequences at the moment
  void insert_seq(codon::Seq::iterator it, const codon::Seq& other);
  void insert_seq(codon::Seq::base_iterator it, const codon::Seq& other);

  //Appends a base to the end of the sequence
  // WARNING: Does not handle wild sequences at the moment
  void push_back(codon::base base);

  //Appends a codon to the end of the sequence
  // WARNING: Does not handle wild sequences at the moment
  void push_back(codon::Codon codon);

  //Appends a sequence to the end of the sequence
  // WARNING: Does not handle wild sequences at the moment
  void push_back(codon::Seq seq);

  //Removes and returns the base specified
  // WARNING: Does not handle wild sequences at the moment
  codon::base pop_base(codon::Seq::base_iterator it);

  //Removes and returns the codon segment specified
  // WARNING: Does not handle wild sequences at the moment
  codon::Codon pop_codon(codon::Seq::base_iterator it, int size_cut = 3);
  //Removes and returns the codon specified
  // WARNING: Does not handle wild sequences at the moment
  codon::Codon pop_codon(codon::Seq::iterator it);

  //Removes and returns a subsequence specified by a start (codon level) and a size of the excision
  //Will throw if edge is reached.
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq pop_seq(codon::Seq::iterator it_start, std::ptrdiff_t size_cut_bp);
  //Removes and returns a subsequence specified by a start (base level) and a size of the excision
  //Will throw if edge is reached.
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq pop_seq(codon::Seq::base_iterator it_start, std::ptrdiff_t size_cut_bp);

  //Removes and returns a subsequence specified by a start and end iterator
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq pop_seq(codon::Seq::iterator it_start, codon::Seq::iterator it_end);

  //Removes and returns a subsequence specified by a start and end iterator
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq pop_seq(codon::Seq::base_iterator bIt_start, codon::Seq::base_iterator bIt_end);
  //Returns a subsequence specified by a start and end iterator (codon level)
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq subseq(codon::Seq::iterator it_start,
                    codon::Seq::iterator it_end) const;
  //Returns a subsequence specified by a start and end iterator (base level)
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq subseq(codon::Seq::const_base_iterator bIt_start,
                    codon::Seq::const_base_iterator bIt_end) const;

  // Copies and returns a left-shifted variant
  // Will be ignored if first Codon is full
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq lshift(std::size_t amount = 1);

  // Copies and returns a right-shifted variant
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq rshift(std::size_t amount = 1);

  // Left shift the sequence inplace
  // Will be ignored if first Codon is full
  // WARNING: Does not handle wild sequences at the moment
  void lshift_inplace(std::size_t amount = 1);

  // Right shift the sequence inplace
  // WARNING: Does not handle wild sequences at the moment
  void rshift_inplace(std::size_t amount = 1);

  //Copies and returns a reversed variant of the entire sequence
  // - shallow (Codon Level)
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq reverse() const;

  //Copies and returns a reversed variant of the entire sequence
  // - deep (Base Level)
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq deep_reverse() const;

  //Reverses the entire sequence inplace - shallow (Codon Level)
  // WARNING: Does not handle wild sequences at the moment
  void reverse_inplace();

  //Reverses the entire sequence inplace
  // - deep (Base Level)
  // WARNING: Does not handle wild sequences at the moment
  void deep_reverse_inplace();

  //Copies and returns a reversed variant of the specified sequence
  // - shallow (Codon Level)
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq reverse(const_iterator it_start,
                     const_iterator it_end) const;

  //Copies and returns a reversed variant of the specified sequence
  // - shallow (Base Level)
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq deep_reverse(const_base_iterator bIt_start,
                          const_base_iterator bIt_end) const;


  //Reverses the specified range of the sequence inplace
  // - shallow (Codon Level)
  // WARNING: Does not handle wild sequences at the moment
  void reverse_inplace(iterator it_start, iterator it_end);

  //Reverses the specified range of the sequence inplace
  // - shallow (Codon Level)
  // WARNING: Does not handle wild sequences at the moment
  void deep_reverse_inplace(base_iterator bIt_start,
                            base_iterator it_end);

  //Copies and returns a flipped variant of the sequence
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq flip() const;

  //Copies and returns a variant sequence with the specified range flipped
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq flip(codon::Seq::const_iterator it_start, codon::Seq::const_iterator it_end) const;

  //Copies and returns a variant sequence with the specified range flipped
  // WARNING: Does not handle wild sequences at the moment
  codon::Seq flip(codon::Seq::const_base_iterator bIt_start, codon::Seq::const_base_iterator bIt_end) const;

  //Flips the sequence inplace
  // WARNING: Does not handle wild sequences at the moment
  void flip_inplace();

  //Flips the specified range of the sequence inplace
  // WARNING: Does not handle wild sequences at the moment
  void flip_inplace(codon::Seq::iterator it_start, codon::Seq::iterator it_end);

  //Flips the specified range of the sequence inplace
  // WARNING: Does not handle wild sequences at the moment
  void flip_inplace(codon::Seq::base_iterator bIt_start, codon::Seq::base_iterator bIt_end);

  // Iterator class for iterating over Codons in a Seq
  template <bool Const, bool Wild>
  class basic_iterator{
    template<bool, bool> friend class basic_iterator;
    using codon_t = std::conditional_t<Const, const Codon, Codon>;
    using meta_t  = std::conditional_t<Wild, codon_t*, util::empty_t>;

    codon_t* _ptr{nullptr};
    NO_UNIQUE_ADDRESS meta_t _meta; //should only take up space when necessary

  public:
    using iterator_concept  = std::conditional_t<Wild,
                                std::bidirectional_iterator_tag,
                                std::contiguous_iterator_tag>;
    using iterator_category = std::conditional_t<Wild,
                                std::bidirectional_iterator_tag,
                                std::contiguous_iterator_tag>;
    using difference_type   = std::ptrdiff_t;
    using value_type        = std::conditional_t<Wild, codon_pair, Codon>;
    using pointer           = std::conditional_t<Wild, codon_pair_ptr<Const>, codon_t*>;
    using reference         = std::conditional_t<Wild, codon_pair_ref<Const>, codon_t&>;

    basic_iterator() = default;
    explicit basic_iterator(codon_t* ptr) requires (!Wild)
      : _ptr{ptr}{}
    explicit basic_iterator(codon_t* ptr) requires Wild
      : _ptr{ptr}, _meta{nullptr} {}
    basic_iterator(codon_t* ptr, codon_t* meta) requires Wild
      : _ptr{ptr}, _meta{meta}{}
    basic_iterator(const basic_iterator<!Const, false>& other) requires Const
      : _ptr{other._ptr} {}
    basic_iterator(const basic_iterator<!Const, true>& other) requires Const && Wild
      : _ptr{other._ptr}, _meta{other._meta} {}

    reference operator*() const {
      if constexpr (Wild) {
        return {*_ptr, (_meta == nullptr || !_meta->is_meta()) ? util::VOID : *_meta};
      } else return *_ptr;
    }
    pointer operator->()  const {
      if constexpr (Wild) {
        return {_ptr, (_meta == nullptr || !_meta->is_meta()) ? &util::VOID : _meta};
      } else return _ptr;
    }
    reference operator[](difference_type n) const {
      if constexpr (Wild) {
        auto copy{*this};
        if (n < 0) {
          while(n++) --copy;
        }
        if (n > 0) {
          while(n--) ++copy;
        }
        return *copy;
      } else return _ptr[n];
    }

    basic_iterator& operator++() {
      ++_ptr;
      if constexpr (Wild) {_meta = _ptr - 1;}
      return *this;
    }
    basic_iterator operator++(int) {
      auto tmp = *this;
      ++_ptr;
      if constexpr (Wild) {_meta = _ptr - 1;}
      return tmp;
    }

    //WARNING: This can make _meta read out of bounds data if idx 0 is reached
    basic_iterator& operator--() {
      --_ptr;
      if constexpr (Wild) {_meta = _ptr - 1;}
      return *this;
    }
    //WARNING: This can make _meta read out of bounds data if idx 0 is reached
    basic_iterator operator--(int) {
      auto tmp = *this;
      --_ptr;
      if constexpr (Wild) {_meta = _ptr - 1;}
      return tmp;
    }

    basic_iterator& operator+=(difference_type n) {
      _ptr += n;
      if constexpr (Wild) { _meta = _ptr - 1;}
      return *this;
    }

    //WARNING: This can make _meta read out of bounds data if idx 0 is reached
    basic_iterator& operator-=(difference_type n) {
      _ptr -= n;
      if constexpr (Wild) { _meta = _ptr - 1;}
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

    friend basic_iterator operator+(difference_type n, const basic_iterator& it) {
      return { it + n };
    }
    difference_type operator-(const basic_iterator& other) const { return _ptr - other._ptr; }

    auto operator<=>(const basic_iterator& other) const { return (_ptr <=> other._ptr);};
    bool operator==(const basic_iterator& other) const { return (_ptr == other._ptr);};

    std::vector<codon::Codon>::iterator to_vec_iter() const {
      return std::vector<codon::Codon>::iterator(_ptr);
    }
    std::vector<codon::Codon>::const_iterator to_vec_const_iter() const {
      return std::vector<codon::Codon>::const_iterator(_ptr);
    }
  };


  // Iterator class for iterating over Bases in a Seq
  // const version will derefence into copy of codon::base
  // mutable version will derefence into codon::base_ref
  template<bool Const, bool Wild>
  class basic_base_iterator{
    template<bool, bool> friend class basic_base_iterator;

    basic_iterator<Const, Wild> _iter{};
    codon::shift _shift{codon::shift::ZERO};

    public:
    using codon_t = std::conditional_t<Const, const Codon, Codon>;
    using iterator_concept  = std::conditional_t<Wild,
                                std::bidirectional_iterator_tag,
                                std::random_access_iterator_tag>;
    using iterator_category = std::conditional_t<Wild,
                                std::bidirectional_iterator_tag,
                                std::random_access_iterator_tag>;
    using difference_type   = std::ptrdiff_t;
    using value_type        = std::conditional_t<Wild, std::pair<base, meta_base>, base>;
    // using pointer           = std::conditional_t<Wild,
    //       std::conditional_t<Const, std::pair<base, meta_base>, base>, //fake pointer
    //       std::conditional_t<Const, std::pair<base_ref, base_ref>, base_ref>>;
    using reference         = std::conditional_t<Const,
          std::conditional_t<Wild, std::pair<base, meta_base>, base>, //fake reference
          std::conditional_t<Wild, std::pair<base_ref, base_ref>, base_ref>>;

    basic_base_iterator() = default;
    basic_base_iterator(codon_t* ptr, codon::shift s) requires (!Wild)
      : _iter{ptr}, _shift{s} {}
    basic_base_iterator(codon_t* ptr, codon_t* meta, codon::shift s) requires Wild
      : _iter{ptr, meta}, _shift{s} {}

    basic_base_iterator(const basic_iterator<Const, Wild>& iter, codon::shift s)
      : _iter{iter}, _shift{s} {}
    basic_base_iterator(const basic_base_iterator<!Const, Wild>& other) requires Const && (!Wild)
      : _iter{other._iter}, _shift{other._shift} {}
    basic_base_iterator(const basic_base_iterator<!Const, Wild>& other) requires Const && Wild
      : _iter{other._iter}, _shift{other._shift} {}

    reference operator*() const {
      if constexpr (Const) {
        if constexpr (Wild) {
          auto& [cdn, meta] = *_iter;
          return {cdn.get_base(_shift), meta.get_base(_shift)};
        } else {
          return _iter->get_base(_shift);
        }
      } else { // not const / mutable base_ref
        if constexpr (Wild) {
          auto& [cdn, meta] = *_iter;
          return {base_ref{&cdn, _shift}, base_ref{&meta, _shift}};
        } else {
          return {&*_iter, _shift};
        }
      }
    }

    reference operator[](difference_type n) const {return *(*this + n);}

    basic_base_iterator& operator++() {
      if (++_shift == shift::ZERO) {
        ++_iter;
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
        --_iter;
      }
      return *this;
    }

    basic_base_iterator operator--(int) {
      basic_base_iterator tmp = *this;
      --*this;
      return tmp;
    }

    bool operator==(const basic_base_iterator& other) const {
      return (_iter == other._iter && _shift == other._shift);
    };
    auto operator<=>(const basic_base_iterator& other) const {
      if ( _iter == other._iter) return _shift <=> other._shift;
      return _iter <=> other._iter;
    };

    basic_base_iterator& operator+=(difference_type n) {
      if constexpr (Wild) {
        if (n < 0) {
          while (n++) --*this;
        } else {
          while (n--) ++*this;
        }
        return *this;
      } else {
        difference_type pos = static_cast<difference_type>(_shift) + n;
        difference_type q = pos / MAX_SHIFT;
        difference_type r = pos % MAX_SHIFT;
        if (r < 0) { r += MAX_SHIFT; q--; }
        _iter += q;
        _shift = static_cast<shift>(r);
        return *this;
      }
    }
    basic_base_iterator& operator-=(difference_type n) {
      return *this += -n;
    }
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
    friend basic_base_iterator operator+(difference_type n, const basic_base_iterator& it) {
      return it + n;
    }
    difference_type operator-(const basic_base_iterator& other) const {
      if constexpr (Wild) {
        difference_type counter{0};
        if (*this > other) {
          while (*this - ++counter != other) {}
        } else {
          while (other - ++counter != *this) {}
        }
        return counter;
      } else {
      return (_iter - other._iter)*static_cast<difference_type>(MAX_SHIFT)
           + static_cast<difference_type>(_shift)
           - static_cast<difference_type>(other._shift);
      }
    }

    // Returns the pointer to the underlying codon. (unsafe)
    codon_t* get_ptr() const requires (!Wild) { return &*_iter;}

    // Returns the pointer to the underlying codon. (unsafe)
    std::pair<codon_t*, codon_t*> get_ptrs() const requires Wild { return _iter;}

    // Returns the shift of the base_iterator in the current codon
    codon::shift get_shift() const { return _shift;}

    // Returns an iterator for the underlying vector storage (unsafe)
    std::vector<codon::Codon>::iterator to_vec_iter() const requires (!Wild) {
      return std::vector<codon::Codon>::iterator(_iter);
    }

    // Returns an iterator for the underlying vector storage at the codon (unsafe)
    std::vector<codon::Codon>::iterator to_vec_iter() const requires Wild {
      return std::vector<codon::Codon>::iterator(&(*_iter[0]));
    }

    // Returns an const iterator for the underlying vector storage
    std::vector<codon::Codon>::const_iterator to_vec_const_iter() const requires (!Wild){
      return std::vector<codon::Codon>::const_iterator(&*_iter);
    }

    // Returns an const iterator for the underlying vector storage
    std::vector<codon::Codon>::const_iterator to_vec_const_iter() const requires Wild {
      return std::vector<codon::Codon>::const_iterator(&(*_iter[0]));
    }
  }; // class Seq::basic_base_iterator
}; // class Seq

}  // namespace codon



// CONSTEXPR DEFINITIONS

constexpr std::size_t codon::Seq::length() const {
    const std::size_t n = seq.size();
    if (n == 0) return 0;
    if (n == 1) return seq.front().length();
    return seq.front().length()
         + seq.back().length()
         + 3*(n - 2);
}

static_assert(std::input_iterator<codon::Seq::iterator>);
static_assert(std::forward_iterator<codon::Seq::iterator>);
static_assert(std::bidirectional_iterator<codon::Seq::iterator>);
static_assert(std::random_access_iterator<codon::Seq::iterator>);
static_assert(std::contiguous_iterator<codon::Seq::iterator>);

static_assert(std::input_iterator<codon::Seq::const_iterator>);
static_assert(std::forward_iterator<codon::Seq::const_iterator>);
static_assert(std::bidirectional_iterator<codon::Seq::const_iterator>);
static_assert(std::random_access_iterator<codon::Seq::const_iterator>);
static_assert(std::contiguous_iterator<codon::Seq::const_iterator>);

static_assert(std::input_iterator<codon::Seq::wild_iterator>);
static_assert(std::forward_iterator<codon::Seq::wild_iterator>);
static_assert(std::bidirectional_iterator<codon::Seq::wild_iterator>);
static_assert(!std::random_access_iterator<codon::Seq::wild_iterator>);
static_assert(!std::contiguous_iterator<codon::Seq::wild_iterator>);

static_assert(std::input_iterator<codon::Seq::wild_const_iterator>);
static_assert(std::forward_iterator<codon::Seq::wild_const_iterator>);
static_assert(std::bidirectional_iterator<codon::Seq::wild_const_iterator>);
static_assert(!std::random_access_iterator<codon::Seq::wild_const_iterator>);
static_assert(!std::contiguous_iterator<codon::Seq::wild_const_iterator>);

static_assert(std::input_iterator<codon::Seq::base_iterator>);
static_assert(std::forward_iterator<codon::Seq::base_iterator>);
static_assert(std::bidirectional_iterator<codon::Seq::base_iterator>);
static_assert(std::random_access_iterator<codon::Seq::base_iterator>);
static_assert(!std::contiguous_iterator<codon::Seq::wild_const_iterator>);

static_assert(std::input_iterator<codon::Seq::const_base_iterator>);
static_assert(std::forward_iterator<codon::Seq::const_base_iterator>);
static_assert(std::bidirectional_iterator<codon::Seq::const_base_iterator>);
static_assert(std::random_access_iterator<codon::Seq::const_base_iterator>);
static_assert(!std::contiguous_iterator<codon::Seq::const_base_iterator>);

static_assert(std::input_iterator<codon::Seq::wild_base_iterator>);
static_assert(std::forward_iterator<codon::Seq::wild_base_iterator>);
static_assert(std::bidirectional_iterator<codon::Seq::wild_base_iterator>);
static_assert(!std::random_access_iterator<codon::Seq::wild_base_iterator>);
static_assert(!std::contiguous_iterator<codon::Seq::wild_base_iterator>);

static_assert(std::input_iterator<codon::Seq::wild_const_base_iterator>);
static_assert(std::forward_iterator<codon::Seq::wild_const_base_iterator>);
static_assert(std::bidirectional_iterator<codon::Seq::wild_const_base_iterator>);
static_assert(!std::random_access_iterator<codon::Seq::wild_const_base_iterator>);
static_assert(!std::contiguous_iterator<codon::Seq::wild_const_base_iterator>);

