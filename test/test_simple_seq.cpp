#include <catch2/catch_test_macros.hpp>
#include <concepts>
#include <cstddef>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <iterator>
#include <numeric>
#include <string>
#include <string_view>
#include <vector>

#include "codon.h"
#include "simple_seq.h"
#include "testing.h"

namespace tconst = test::constants;
using namespace codon;

void seq_constr_from_sv();
void seq_constr_from_size();
void seq_constr_from_codon();
void seq_constr_from_seq();

void seq_getter_subscript();
void seq_getter_sizes();
void seq_getter_to_string();
void seq_getter_back_front();
void seq_getter_subseq();

void seq_setter_insertion();
void seq_setter_push();

void seq_overload_eq();

void seq_modify_erase();
void seq_modify_shift();
void seq_modify_flip();
void seq_modify_reverse();

// INFO: ==> ENTRY POINT

test::Result test::seq_test_basic() {
  try {
    REQUIRE(seq_static_asserts() == Result::Pass);
    REQUIRE(seq_basic_constr() == Result::Pass);
    REQUIRE(seq_basic_getters() == Result::Pass);
    REQUIRE(seq_basic_setters() == Result::Pass);
    REQUIRE(seq_basic_overloads() == Result::Pass);
    REQUIRE(seq_basic_modifiers() == Result::Pass);
  } catch (const std::exception& e) {
    std::cerr << "Error encountered in seq_basic:\n" << e.what();
    return Result::Fail;
  }
  return Result::Pass;
}

test::Result test::seq_static_asserts() {
  static_assert(std::forward_iterator<codon::simple_seq::iterator>);
  static_assert(std::bidirectional_iterator<codon::simple_seq::iterator>);
  static_assert(std::random_access_iterator<codon::simple_seq::iterator>);
  static_assert(std::contiguous_iterator<codon::simple_seq::iterator>);
  static_assert(std::permutable<codon::simple_seq::iterator>);
  static_assert(std::ranges::contiguous_range<codon::simple_seq>);

  static_assert(std::forward_iterator<codon::simple_seq::iterator>);
  static_assert(std::bidirectional_iterator<codon::simple_seq::iterator>);
  static_assert(std::random_access_iterator<codon::simple_seq::base_iterator>);
  static_assert(
      std::indirectly_writable<codon::simple_seq::base_iterator, codon::base>);
  static_assert(std::sortable<codon::simple_seq::base_iterator>);
  static_assert(std::permutable<codon::simple_seq::base_iterator>);
  static_assert(
      !std::indirectly_writable<codon::simple_seq::const_base_iterator,
                                codon::base>);
  static_assert(std::convertible_to<codon::simple_seq::base_iterator,
                                    codon::simple_seq::const_base_iterator>);
  static_assert(!std::convertible_to<codon::simple_seq::const_base_iterator,
                                     codon::simple_seq::base_iterator>);
  static_assert(std::convertible_to<codon::simple_seq::iterator,
                                    codon::simple_seq::const_iterator>);
  static_assert(!std::convertible_to<codon::simple_seq::const_iterator,
                                     codon::simple_seq::iterator>);
  return Result::Pass;
}

test::Result test::seq_basic_constr() {
  seq_constr_from_sv();
  seq_constr_from_size();
  seq_constr_from_codon();
  seq_constr_from_seq();
  return test::Result::Pass;
}

test::Result test::seq_basic_getters() {
  seq_getter_subscript();
  seq_getter_sizes();
  seq_getter_to_string();
  seq_getter_back_front();
  seq_getter_subseq();
  return test::Result::Pass;
}

test::Result test::seq_basic_setters() {
  seq_setter_insertion();
  seq_setter_push();
  return test::Result::Pass;
}

test::Result test::seq_basic_overloads() {
  seq_overload_eq();
  return test::Result::Pass;
}

test::Result test::seq_basic_modifiers() {
  seq_modify_erase();
  seq_modify_shift();
  seq_modify_flip();
  seq_modify_reverse();
  return test::Result::Pass;
}

void seq_constr_from_sv() {
  codon::simple_seq dummy{tconst::EcoliK12_recA_dna};
  auto split_strv_dummy{tconst::create_codons()};
  for (std::size_t idx{0}; idx < split_strv_dummy.size(); ++idx) {
    REQUIRE(dummy[idx].to_strv() == split_strv_dummy[idx]);
  }
  codon::simple_seq dummy_ascii{tconst::RANDOM_ASCII,
                                codon::IO_FORMAT::cdn_ASCII};
  for (std::size_t idx{0}; idx < dummy_ascii.size(); idx++) {
    REQUIRE(dummy_ascii[idx].to_strv() == tconst::RANDOM_ASCII_strv_vec[idx]);
  }
  // Not implemented yet in seq.cpp
  REQUIRE_THROWS(
      codon::simple_seq(tconst::EcoliK12_recA_dna, codon::IO_FORMAT::cdn_BIN));
  REQUIRE_THROWS(
      codon::simple_seq(tconst::EcoliK12_recA_dna, codon::IO_FORMAT::cdn_NUM));
  REQUIRE_THROWS(
      codon::simple_seq(tconst::EcoliK12_recA_dna, codon::IO_FORMAT::fna_RNA));
  REQUIRE_THROWS(
      codon::simple_seq(tconst::EcoliK12_recA_dna, codon::IO_FORMAT::fna_PROT));
}

void seq_constr_from_size() {
  codon::simple_seq sequence{30};
  REQUIRE(sequence.capacity() == 30);
}

void seq_constr_from_codon() {
  codon::Codon cdn{"ATG"};
  codon::simple_seq sequence{cdn};
  REQUIRE(sequence.size() == 1);
  REQUIRE(sequence.front() == cdn);
}

void seq_constr_from_seq() {
  codon::simple_seq original{tconst::EcoliK12_recA_dna};
  codon::simple_seq from_seq_copy{original};
  REQUIRE(original == from_seq_copy);
  codon::simple_seq from_seq_move{std::move(from_seq_copy)};
  REQUIRE(original == from_seq_move);
  codon::simple_seq* ptr_to_original = &original;
  codon::simple_seq from_ptr_copy{ptr_to_original};
  REQUIRE(original == from_ptr_copy);
}

void seq_getter_subscript() {
  codon::simple_seq sequence{tconst::EcoliK12_recA_dna};
  const codon::Codon const_cdn_start{sequence[0]};
  codon::Codon mut_cdn_end{sequence[353]};
  REQUIRE(const_cdn_start.to_string() == "ATG");
  REQUIRE(mut_cdn_end.to_string() == "TAA");
}

void seq_getter_sizes() {
  codon::simple_seq sequence{tconst::EcoliK12_recA_dna};
  REQUIRE(sequence.size() == tconst::EcoliK12_recA_CDN_LEN);
  REQUIRE(sequence.length() == tconst::EcoliK12_recA_BASE_LEN);
  REQUIRE(sequence.length() == tconst::EcoliK12_recA_BASE_LEN);

  codon::simple_seq fragmented{tconst::RANDOM_ASCII,
                               codon::IO_FORMAT::cdn_ASCII};
  REQUIRE(fragmented.size() == tconst::RANDOM_ASCII_CDN_LEN);
  REQUIRE(fragmented.length() ==
          tconst::RANDOM_ASCII_CDN_LEN * 3);  // start and end are full ones
}

void seq_getter_to_string() {
  codon::simple_seq fragmented{tconst::RANDOM_ASCII,
                               codon::IO_FORMAT::cdn_ASCII};

  REQUIRE(fragmented.to_string() == tconst::RANDOM_ASCII_strv);
  REQUIRE(fragmented.to_string(codon::cdn_ASCII) == tconst::RANDOM_ASCII);
  std::string concatenated =
      std::accumulate(tconst::RANDOM_ASCII_strv_vec.begin(),
                      tconst::RANDOM_ASCII_strv_vec.end(), std::string{},
                      [](std::string a, std::string_view b) {
                        if (a.size()) a.push_back('-');
                        return a += b;
                      });
  REQUIRE(fragmented.to_string(codon::fna_DNA, "-") == concatenated);
  codon::simple_seq full{tconst::EcoliK12_recA_dna};
  REQUIRE(full.to_string(codon::IO_FORMAT::fna_PROT_w, "-") ==
          tconst::EcoliK12_recA_prot);
  REQUIRE(full.to_string(codon::IO_FORMAT::fna_RNA, "-") ==
          tconst::EcoliK12_recA_rna);
}

void seq_getter_back_front() {
  codon::simple_seq sequence{tconst::EcoliK12_recA_dna};
  const codon::Codon& front = sequence.front();
  const codon::Codon& back = sequence.back();
  REQUIRE(front == sequence[0]);
  REQUIRE(back == sequence[sequence.size() - 1]);
  codon::Codon& mut_front = sequence.front();
  codon::Codon& mut_back = sequence.back();
  mut_back = codon::Codon("VOID");
  mut_front = codon::Codon("VOID");
  REQUIRE(sequence.front().length() == 0);
  REQUIRE(sequence.back().length() == 0);
}

void seq_getter_subseq() {
  codon::simple_seq dummy{"AAAGGGCCCTTT"};
  codon::simple_seq prefix = dummy.subseq(dummy.begin(), dummy.end() - 1);
  REQUIRE(prefix.to_string() == "AAAGGGCCC");
  codon::simple_seq suffix =
      dummy.subseq(dummy.base_begin() + 2, dummy.base_end());
  REQUIRE(suffix.to_string() == "AGGGCCCTTT");
}

void seq_setter_insertion() {
  codon::simple_seq sequence{"AAAGGGCCCAAAGGGCCC"};
  codon::base insert_base = codon::base::T;
  codon::Codon insert_cdn{"TT"};
  codon::simple_seq insert_seq{"TTTT"};

  sequence.insert(sequence.base_begin() + 3, insert_base);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-TGG-GCC-CAA-AGG-GCC-C");
  sequence.insert(sequence.base_end() - 1, insert_base);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-TGG-GCC-CAA-AGG-GCC-TC");
  sequence.insert(sequence.begin(), insert_cdn);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "TTA-AAT-GGG-CCC-AAA-GGG-CCT-C");
  sequence.insert(sequence.base_end() - 1, insert_cdn);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "TTA-AAT-GGG-CCC-AAA-GGG-CCT-TTC");
  sequence.insert(sequence.base_begin() + 7, insert_cdn);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "TTA-AAT-GTT-GGC-CCA-AAG-GGC-CTT-TC");
  sequence.insert(sequence.end() - 1, insert_seq);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "TTA-AAT-GTT-GGC-CCA-AAG-GGC-CTT-TTT-TTC");
  sequence.insert(sequence.base_begin() + 11, insert_seq);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "TTA-AAT-GTT-GGT-TTT-CCC-AAA-GGG-CCT-TTT-TTT-C");
}

void seq_setter_push() {
  codon::simple_seq sequence{"AAA"};
  sequence.push_back(codon::simple_seq{"GGGG"});
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") == "AAA-GGG-G");
  sequence.push_back(codon::simple_seq{"CCC"});
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-GGG-GCC-C");
  sequence.push_back(codon::simple_seq{"T"});
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-GGG-GCC-CT");

  sequence.push_back(codon::Codon{"AA"});
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-GGG-GCC-CTA-A");
  sequence.push_back(codon::Codon{"G"});
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-GGG-GCC-CTA-AG");
  sequence.push_back(codon::Codon{"C"});
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-GGG-GCC-CTA-AGC");
  sequence.push_back(codon::Codon{"TTT"});
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-GGG-GCC-CTA-AGC-TTT");

  sequence.push_back(codon::base::A);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-GGG-GCC-CTA-AGC-TTT-A");
  sequence.push_back(codon::base::G);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-GGG-GCC-CTA-AGC-TTT-AG");
  sequence.push_back(codon::base::C);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-GGG-GCC-CTA-AGC-TTT-AGC");
}

test::Result verify_erase_seq() {
  codon::simple_seq sequence{"AAAGGGGCCCTAAGCTTTAGC"};

  codon::simple_seq popped =
      sequence.subseq(sequence.begin(), std::next(sequence.begin(), 2));
  sequence.erase(sequence.begin(), std::next(sequence.begin(), 2));
  // AAA-GGG-GCC-CTA-AGC-TTT-AGC
  // ^^^-----^^^----------------
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "GCC-CTA-AGC-TTT-AGC");
  REQUIRE(popped.to_string(codon::IO_FORMAT::fna_DNA, "-") == "AAA-GGG");
  popped = sequence.subseq(sequence.begin(), 3);
  sequence.erase(sequence.begin(), 3);
  // GCC-CTA-AGC-TTT-AGC
  // ^^^---------^^^----
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") == "TTT-AGC");
  REQUIRE(popped.to_string(codon::IO_FORMAT::fna_DNA, "-") == "GCC-CTA-AGC");
  REQUIRE(popped.size() == 3);
  REQUIRE(popped.length() == 9);

  sequence = codon::simple_seq{"AAAGGGGCCCTAAGCTTTAGC"};

  popped = sequence.subseq(std::next(sequence.base_begin(), 1),
                           std::next(sequence.base_begin(), 8));
  sequence.erase(std::next(sequence.base_begin(), 1),
                 std::next(sequence.base_begin(), 8));
  // AAA-GGG-GCC-CTA-AGC-TTT-AGC
  // -^--------^----------------
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "ACC-TAA-GCT-TTA-GC");
  REQUIRE(popped.to_string(codon::IO_FORMAT::fna_DNA, "-") == "AA-GGG-GC");
  popped = sequence.subseq(std::next(sequence.base_begin(), 2), 4);
  sequence.erase(std::next(sequence.base_begin(), 2), 4);
  // ACC-TAA-GCT-TTA-GC
  // --^-----^---------
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "ACG-CTT-TAG-C");
  REQUIRE(popped.to_string(codon::IO_FORMAT::fna_DNA, "-") == "C-TAA");
  REQUIRE(popped.length() == 4);

  return test::Result::Pass;
}

test::Result verify_erase_codon() {
  codon::simple_seq sequence{"AAAGGGGCCCTAAGCTTTAGC"};
  // AAA-GGG-GCC-CTA-AGC-TTT-AGC
  // ~~~~~~~~~~~~^^^~~~~~~~~~~~~~~
  codon::Codon popped = sequence[3];
  sequence.erase(std::next(sequence.begin(), 3), 1);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-GGG-GCC-AGC-TTT-AGC");
  REQUIRE(popped.to_strv() == "CTA");

  // AAA-GGG-GCC-AGC-TTT-AGC
  // ~~~~~~~~~~^~^^~~~~~~~~~~~
  auto start = sequence.base_begin() + 8;
  auto stop = sequence.base_begin() + 11;
  popped = sequence.subseq(start, stop).front();
  sequence.erase(start, stop);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-GGG-GCC-TTT-AGC");
  REQUIRE(popped.to_strv() == "CAG");

  // AAA-GGG-GCC-TTT-AGC
  // ~~~~~~~~~^^~~~~~~~~~~~~
  start = sequence.base_begin() + 7;
  stop = start + 2;
  popped = sequence.subseq(start, stop).front();
  sequence.erase(start, stop);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-GGG-GTT-TAG-C");
  REQUIRE(popped.to_strv() == "CC");

  return test::Result::Pass;
}

test::Result verify_erase_base() {
  codon::simple_seq sequence{"AAAAAAAAACAAAAAGAATAAAAA"};

  // AAA-AAA-AAA-CAA-AAA-GAA-TAA-AAA
  // ~~~~~~~~~~~~^~~~~~~~~~~~~~~~~
  codon::base popped = sequence.subseq(std::next(sequence.base_begin(), 9), 1)
                           .front()
                           .get_base();
  sequence.erase(std::next(sequence.base_begin(), 9), 1);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-AAA-AAA-AAA-AAG-AAT-AAA-AA");
  REQUIRE(codon::enum_to_strv(popped) == 'C');

  // AAA-AAA-AAA-AAA-AAG-AAT-AAA-AA
  // ~~~~~~~~~~~~~~~~~~^~~~~~~~~~~~
  popped = sequence.subseq(std::next(sequence.base_begin(), 14), 1)
               .front()
               .get_base();
  sequence.erase(std::next(sequence.base_begin(), 14), 1);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-AAA-AAA-AAA-AAA-ATA-AAA-A");
  REQUIRE(codon::enum_to_strv(popped) == 'G');

  // AAA-AAA-AAA-AAA-AAA-ATA-AAA-A
  // ~~~~~~~~~~~~~~~~~~~~~^~~~~~~~
  popped = sequence.subseq(std::next(sequence.base_begin(), 16), 1)
               .front()
               .get_base();
  sequence.erase(std::next(sequence.base_begin(), 16), 1);
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AAA-AAA-AAA-AAA-AAA-AAA-AAA");
  REQUIRE(codon::enum_to_strv(popped) == 'T');

  return test::Result::Pass;
}

void seq_modify_erase() {
  REQUIRE(verify_erase_seq() == test::Result::Pass);
  REQUIRE(verify_erase_codon() == test::Result::Pass);
  REQUIRE(verify_erase_base() == test::Result::Pass);
}

void seq_overload_eq() {
  const codon::simple_seq seq_one{"AGTCAC"};
  const codon::simple_seq seq_two = seq_one;
  const codon::simple_seq seq_three{"AGCCAC"};

  REQUIRE(seq_one == seq_two);
  REQUIRE(seq_one != seq_three);
}

void seq_modify_shift() {
  codon::simple_seq original{"AGTTACGAGCCCTATTA"};
  codon::simple_seq sequence = original;
  //  "AGT-TAC-GAG-CCC-TAT-TA"
  codon::simple_seq r_seq = sequence.rshift();
  REQUIRE(r_seq.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AG-TTA-CGA-GCC-CTA-TTA");
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AGT-TAC-GAG-CCC-TAT-TA");
  sequence.rshift_inplace();
  REQUIRE(r_seq.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          sequence.to_string(codon::IO_FORMAT::fna_DNA, "-"));

  codon::simple_seq l_seq = sequence.lshift();
  REQUIRE(l_seq.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AGT-TAC-GAG-CCC-TAT-TA");
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AG-TTA-CGA-GCC-CTA-TTA");
  sequence.lshift_inplace();
  REQUIRE(l_seq.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          sequence.to_string(codon::IO_FORMAT::fna_DNA, "-"));

  REQUIRE(original.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          sequence.to_string(codon::IO_FORMAT::fna_DNA, "-"));

  r_seq = sequence.rshift(2);
  REQUIRE(r_seq.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "A-GTT-ACG-AGC-CCT-ATT-A");
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AGT-TAC-GAG-CCC-TAT-TA");
  sequence.rshift_inplace(2);
  REQUIRE(r_seq.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          sequence.to_string(codon::IO_FORMAT::fna_DNA, "-"));
  REQUIRE(sequence.rshift(3) == sequence);

  l_seq = sequence.lshift(2);
  REQUIRE(l_seq.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "AGT-TAC-GAG-CCC-TAT-TA");
  REQUIRE(sequence.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          "A-GTT-ACG-AGC-CCT-ATT-A");
  sequence.lshift_inplace(2);
  REQUIRE(l_seq.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          sequence.to_string(codon::IO_FORMAT::fna_DNA, "-"));
  REQUIRE(sequence.lshift(3) == sequence);

  codon::simple_seq empty{codon::Codon("VOID")};
  REQUIRE_THROWS(empty.rshift());
  REQUIRE_THROWS(empty.lshift());
  REQUIRE_THROWS(original.lshift());
}

void seq_modify_flip() {
  codon::simple_seq original{"AGCTAGA"};
  codon::simple_seq sequence = original;
  codon::simple_seq flipped = sequence.flip();
  REQUIRE(flipped.to_string(codon::IO_FORMAT::fna_DNA, "-") == "TCG-ATC-T");
  REQUIRE(sequence == original);
  flipped.flip_inplace();
  REQUIRE(flipped.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          sequence.to_string(codon::IO_FORMAT::fna_DNA, "-"));
  REQUIRE(original.to_string(codon::IO_FORMAT::fna_DNA, "-") ==
          sequence.to_string(codon::IO_FORMAT::fna_DNA, "-"));

  flipped = sequence.flip(std::next(sequence.begin()), sequence.end());
  REQUIRE(flipped.to_string(codon::IO_FORMAT::fna_DNA, "-") == "AGC-ATC-T");
  REQUIRE(sequence == original);
  flipped.flip_inplace(std::prev(flipped.end()), flipped.end());
  REQUIRE(flipped.to_string(codon::IO_FORMAT::fna_DNA, "-") == "AGC-ATC-A");
  flipped = sequence.flip(std::next(sequence.base_begin()),
                          std::next(sequence.base_begin(), 4));
  REQUIRE(flipped.to_string(codon::IO_FORMAT::fna_DNA, "-") == "ACG-AAG-A");
  REQUIRE(sequence == original);
  flipped.flip_inplace(std::next(flipped.base_begin(), 2), flipped.base_end());
  REQUIRE(flipped.to_string(codon::IO_FORMAT::fna_DNA, "-") == "ACC-TTC-T");
}

std::string seqstring(const codon::simple_seq& seq) {
  return seq.to_string(codon::IO_FORMAT::fna_DNA, "-");
}

codon::simple_seq get_sequence() {
  return codon::simple_seq("AGCTAGAATATGCATACACCCAT");
}
void seq_modify_reverse() {
  codon::simple_seq sequence{get_sequence()};
  // AGC-TAG-AAT-ATG-CAT-ACA-CCC-AT
  // reverse
  // reverse (iterator, iterator)
  // reverse_inplace
  // reverse_inplace (iterator, iterator)
  codon::simple_seq reversed{sequence.reverse()};
  REQUIRE(seqstring(reversed) == "AT-CCC-ACA-CAT-ATG-AAT-TAG-AGC");
  REQUIRE(sequence == get_sequence());
  reversed.reverse_inplace();
  REQUIRE(reversed == get_sequence());

  // AGC-TAG-AAT-ATG-CAT-ACA-CCC-AT
  // ~~~~~~~~^^^ ^^^ ^^^ ^^^ ^^^~~~
  reversed = sequence.reverse(std::next(sequence.begin(), 2),
                              std::next(sequence.begin(), 7));
  REQUIRE(seqstring(reversed) == "AGC-TAG-CCC-ACA-CAT-ATG-AAT-AT");
  REQUIRE(sequence == get_sequence());
  //
  // AGC-TAG-CCC-ACA-CAT-ATG-AAT-AT
  // ^^^ ^^^ ^^^ ^^^~~~~~~~~~~~~~~~
  reversed.reverse_inplace(reversed.begin(), std::next(reversed.begin(), 4));
  REQUIRE(seqstring(reversed) == "ACA-CCC-TAG-AGC-CAT-ATG-AAT-AT");

  sequence = get_sequence();
  // AGC-TAG-AAT-ATG-CAT-ACA-CCC-AT
  reversed = sequence.deep_reverse();
  REQUIRE(seqstring(reversed) == "TAC-CCA-CAT-ACG-TAT-AAG-ATC-GA");
  REQUIRE(sequence == get_sequence());

  reversed.deep_reverse_inplace();
  REQUIRE(sequence == reversed);

  // AGC-TAG-AAT-ATG-CAT-ACA-CCC-AT
  // ~~~~~~~~~~~~~~~~~~^ ^^^ ^^^ ^^|
  reversed = sequence.deep_reverse(std::ranges::prev(sequence.base_end(), 9),
                                   sequence.base_end());
  REQUIRE(seqstring(reversed) == "AGC-TAG-AAT-ATG-CAT-ACC-CAC-AT");
  REQUIRE(sequence == get_sequence());

  reversed.deep_reverse_inplace(std::ranges::prev(reversed.base_end(), 9),
                                reversed.base_end());
  REQUIRE(sequence == reversed);

  reversed = get_sequence();
  reversed.deep_reverse_inplace();
  REQUIRE(seqstring(reversed) == "TAC-CCA-CAT-ACG-TAT-AAG-ATC-GA");

  reversed = get_sequence();
  reversed.deep_reverse_inplace(std::next(reversed.base_begin(), 10),
                                std::next(reversed.base_begin(), 16));
  // AGC-TAG-AAT-ATG-CAT-ACA-CCC-AT
  // ~~~~~~~~~~~~~^^ ^^^ ^~~~~~~~~~
  REQUIRE(seqstring(reversed) == "AGC-TAG-AAT-AAT-ACG-TCA-CCC-AT");

  // exceptions
  REQUIRE_THROWS(reversed.deep_reverse_inplace(
      reversed.base_begin(), std::next(reversed.base_end(), 1)));
  REQUIRE_THROWS(reversed.deep_reverse_inplace(
      std::prev(reversed.base_begin(), 1), reversed.base_end()));
  REQUIRE_THROWS(
      reversed.reverse_inplace(reversed.begin(), std::next(reversed.end(), 1)));
  REQUIRE_THROWS(
      reversed.reverse_inplace(std::prev(reversed.begin(), 1), reversed.end()));

  REQUIRE_THROWS(reversed.reverse_inplace(reversed.end(), reversed.begin()));
  REQUIRE_THROWS(reversed.deep_reverse_inplace(reversed.base_end(),
                                               reversed.base_begin()));

  reversed = get_sequence();
  // AGC-TAG-AAT-ATG-CAT-ACA-CCC-AT

  REQUIRE_THROWS(
      sequence.reverse(std::next(sequence.begin(), 2),
                       sequence.end()));  // would put an incomplete codon in
                                          // the middle of the sequence
}
