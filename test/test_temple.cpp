#include "catch2/catch_test_macros.hpp"
#include "catch2/matchers/catch_matchers.hpp"
#include "catch2/matchers/catch_matchers_range_equals.hpp"
#include "codon.h"
#include "temple.h"
#include "testing.h"
#include "string_view"
#include <array>
#include <iterator>
#include <optional>
#include <span>
#include <tuple>
#include <vector>

static_assert(codon::Hashable<codon::Codon>);

void func_build_str();

void func_convert();
void func_decay_wild();
void func_find_max_occurence();

void build_str_dna();
void build_str_rna();
void build_str_prot(); //includes wide representation
void build_str_ascii();
void build_str_num();
void build_str_bin();

using namespace test;

Result test::temple_main_test() {

  static_assert(std::regular<codon::Codon>);
  static_assert(std::ranges::range<std::array<codon::Codon, 4>>);
  static_assert(codon::Hashable<codon::Codon>);

  func_find_max_occurence();
  func_decay_wild();
  func_convert();
  //func_build_str();
  return Result::Pass;
}

void func_build_str(){
  build_str_dna();
  build_str_rna();
  build_str_prot(); //includes wide representation
  build_str_ascii();
  build_str_num();
  build_str_bin();
}

void build_str_dna(){
  using FMT = codon::IO_FORMAT;

  codon::Codon cdn("TAC");
  std::string cdn_three = codon::build_str<FMT::fna_DNA>(cdn);
  REQUIRE(cdn_three == "TAC");
  cdn_three = codon::build_str<FMT::fna_DNA>(cdn, {codon::NRML, codon::NRML, codon::NRML});
  REQUIRE(cdn_three == "TAC");
  cdn_three = codon::build_str<FMT::fna_DNA>(cdn, {codon::NRML, codon::XCLD, codon::STRC});
  REQUIRE(cdn_three == "TBM");

  cdn = codon::Codon("GT");
  std::string cdn_two = codon::build_str<FMT::fna_DNA>(cdn);
  REQUIRE(cdn_three == "GT");
  cdn_three = codon::build_str<FMT::fna_DNA>(cdn, {codon::NRML, codon::NRML, codon::NRML});
  REQUIRE(cdn_three == "GT");
  cdn_three = codon::build_str<FMT::fna_DNA>(cdn, {codon::BOND, codon::BOND, codon::STRC});
  REQUIRE(cdn_three == "SN"); // !STRC not used

  cdn = codon::Codon("A");
  std::string cdn_one = codon::build_str<FMT::fna_DNA>(cdn);
  REQUIRE(cdn_one == "A");
  cdn_three = codon::build_str<FMT::fna_DNA>(cdn, {codon::STRC, codon::NRML, codon::NRML});
  REQUIRE(cdn_three == "R");
  cdn_three = codon::build_str<FMT::fna_DNA>(cdn, {codon::BOND, codon::NRML, codon::STRC});
  REQUIRE(cdn_three == "."); // !NRML and STRC not used

  REQUIRE_THROWS(
      codon::build_str<FMT::fna_DNA>(codon::Codon())); // empty codon
  REQUIRE_THROWS(
      codon::build_str<FMT::fna_DNA>(codon::Codon("AGT"), codon::Codon("AGT")) // meta is not meta
      );
}
void build_str_rna(){
  using FMT = codon::IO_FORMAT;

  codon::Codon cdn("TAC");
  std::string cdn_three = codon::build_str<FMT::fna_RNA>(cdn);
  REQUIRE(cdn_three == "TAC");
  cdn_three = codon::build_str<FMT::fna_RNA>(cdn, {codon::NRML, codon::NRML, codon::NRML});
  REQUIRE(cdn_three == "UAC");
  cdn_three = codon::build_str<FMT::fna_RNA>(cdn, {codon::NRML, codon::XCLD, codon::STRC});
  REQUIRE(cdn_three == "UBM");

  cdn = codon::Codon("GT");
  std::string cdn_two = codon::build_str<FMT::fna_RNA>(cdn);
  REQUIRE(cdn_three == "GU");
  cdn_three = codon::build_str<FMT::fna_RNA>(cdn, {codon::NRML, codon::NRML, codon::NRML});
  REQUIRE(cdn_three == "GU");
  cdn_three = codon::build_str<FMT::fna_RNA>(cdn, {codon::BOND, codon::BOND, codon::STRC});
  REQUIRE(cdn_three == "SN"); // !STRC not used

  cdn = codon::Codon("T");
  std::string cdn_one = codon::build_str<FMT::fna_RNA>(cdn);
  REQUIRE(cdn_one == "U");
  cdn_three = codon::build_str<FMT::fna_RNA>(cdn, {codon::STRC, codon::NRML, codon::NRML});
  REQUIRE(cdn_three == "Y");
  cdn_three = codon::build_str<FMT::fna_RNA>(cdn, {codon::BOND, codon::NRML, codon::STRC});
  REQUIRE(cdn_three == "N"); // !NRML and STRC not used

  REQUIRE_THROWS(
      codon::build_str<FMT::fna_RNA>(codon::Codon())); // empty codon
  REQUIRE_THROWS(
      codon::build_str<FMT::fna_RNA>(codon::Codon("AGT"), codon::Codon("AGT")) // meta is not meta
      );
}

void build_str_prot(){
  using FMT = codon::IO_FORMAT;
  using TREAT = codon::treat_as;
  using conversion_tuple = std::tuple<codon::Codon, codon::Codon>;

  codon::Codon cdn_clean("TAC");
  std::string cdn_clean_str = codon::build_str<FMT::fna_PROT>(cdn_clean);
  std::string cdn_clean_str_wide = codon::build_str<FMT::fna_PROT_w>(cdn_clean);
  REQUIRE(cdn_clean_str == "Y");
  REQUIRE(cdn_clean_str_wide == "Tyr");

  codon::Codon cdn_strong("TAR", TREAT::META); // -> TAA, TAG -> X, X
  codon::Codon conv_strong{codon::NRML, codon::NRML, codon::STRC};
  std::string cdn_strong_str = codon::build_str<FMT::fna_PROT>(cdn_strong, conv_strong);
  std::string cdn_strong_str_wide = codon::build_str<FMT::fna_PROT_w>(cdn_strong, conv_strong);
  REQUIRE(cdn_strong_str == "X");
  REQUIRE(cdn_strong_str_wide == "Ter");

  codon::Codon cdn_weak("TAH", TREAT::META); // -> TAA, TAC, TAT -> X, Y, Y
  codon::Codon conv_weak{codon::NRML, codon::NRML, codon::XCLD};
  std::string cdn_weak_str = codon::build_str<FMT::fna_PROT>(cdn_weak, conv_weak);
  std::string cdn_weak_str_wide = codon::build_str<FMT::fna_PROT_w>(cdn_weak, conv_weak);
  REQUIRE(cdn_weak_str == "Y");
  REQUIRE(cdn_weak_str == "Tyr");

  std::array<conversion_tuple, 8> failing{
    // Ambigous BOND Fail -> TAA, TAG, TAC, TAT -> X, X, Y, Y
    conversion_tuple{codon::Codon("TAN", TREAT::META), {codon::NRML, codon::NRML, codon::BOND}},
    // Ambigous STRC Fail -> TAG, TAC -> X, Y
    conversion_tuple{codon::Codon("TAK", TREAT::META), {codon::NRML, codon::NRML, codon::STRC}},
    // Ambigous STRC Fail -> TAA, TAC -> X, Y
    conversion_tuple{codon::Codon("TAM", TREAT::META), {codon::NRML, codon::NRML, codon::STRC}},
    // incomplete
    conversion_tuple{codon::Codon("GT"), codon::Codon()},
    // incomplete
    conversion_tuple{codon::Codon("A"), codon::Codon()},
    // empty base
    conversion_tuple{codon::Codon(), codon::Codon()},
    // meta fail
    conversion_tuple{codon::Codon("GA"), codon::Codon("AGT")},
  };
  // { "TAA", "UAA", "Ter", 'X'},
  // { "TAG", "UAG", "Ter", 'X'},
  // { "TAC", "UAC", "Tyr", 'Y'},
  // { "TAT", "UAU", "Tyr", 'Y'},
  for (const auto&[cdn, meta]: failing) {
    REQUIRE_THROWS(codon::build_str<FMT::fna_PROT>(cdn, meta));
    REQUIRE_THROWS(codon::build_str<FMT::fna_PROT_w>(cdn, meta));
  }
}

void build_str_ascii(){
  using FMT = codon::IO_FORMAT;
  using TREAT = codon::treat_as;
  using conversion_tuple = std::tuple<codon::Codon, codon::Codon>;

  conversion_tuple cdn_3{codon::Codon("CGN"), {codon::NRML, codon::NRML, codon::BOND}};
  conversion_tuple cdn_2{codon::Codon("MA"),  {codon::STRC, codon::NRML, codon::NRML}};
  conversion_tuple cdn_1{codon::Codon("."),   {codon::BOND, codon::NRML, codon::NRML}};

  std::string cdn_3_str = std::apply(codon::build_str<FMT::cdn_ASCII>, cdn_3);
  REQUIRE(cdn_3_str == "B!f"); //  B=11000011 f=11100111
  std::string cdn_2_str = std::apply(codon::build_str<FMT::cdn_ASCII>, cdn_2);
  REQUIRE(cdn_3_str == "_!2"); //  _=11100000 2=10001000
  std::string cdn_1_str = std::apply(codon::build_str<FMT::cdn_ASCII>, cdn_1);
  REQUIRE(cdn_3_str == "o!&"); //  o=11110000 2=01000000

  std::array<conversion_tuple, 8> failing{
    // empty base building VOID
    conversion_tuple{codon::Codon(), codon::Codon()},
    // meta fail
    conversion_tuple{codon::Codon("AG"), codon::Codon("TCT")}
  };
  for (const auto&[cdn, meta]: failing) {
    REQUIRE_THROWS(codon::build_str<FMT::cdn_ASCII>(cdn, meta));
  }
}

void build_str_num() {
  using FMT = codon::IO_FORMAT;
  using TREAT = codon::treat_as;
  using conversion_tuple = std::tuple<codon::Codon, codon::Codon>;

  conversion_tuple cdn_3{codon::Codon("CGN"), {codon::NRML, codon::NRML, codon::BOND}};
  conversion_tuple cdn_2{codon::Codon("MA"),  {codon::STRC, codon::NRML, codon::NRML}};
  conversion_tuple cdn_1{codon::Codon("."),   {codon::BOND, codon::NRML, codon::NRML}};

  std::string cdn_3_str = std::apply(codon::build_str<FMT::cdn_NUM>, cdn_3);
  REQUIRE(cdn_3_str == "3!231"); //  00000011=3 11100111=231
  std::string cdn_2_str = std::apply(codon::build_str<FMT::cdn_NUM>, cdn_2);
  REQUIRE(cdn_3_str == "32!136"); //  00100000=32 10001000=136
  std::string cdn_1_str = std::apply(codon::build_str<FMT::cdn_NUM>, cdn_1);
  REQUIRE(cdn_3_str == "48!64"); //  00110000=48 01000000=64

  std::array<conversion_tuple, 8> failing{
    // empty base building VOID
    conversion_tuple{codon::Codon(), codon::Codon()},
    // meta fail
    conversion_tuple{codon::Codon("AG"), codon::Codon("TCT")}
  };
  for (const auto&[cdn, meta]: failing) {
    REQUIRE_THROWS(codon::build_str<FMT::cdn_NUM>(cdn, meta));
  }
}

void build_str_bin(){
  using FMT = codon::IO_FORMAT;
  using TREAT = codon::treat_as;
  using conversion_tuple = std::tuple<codon::Codon, codon::Codon>;

  conversion_tuple cdn_3{codon::Codon("CGN"), {codon::NRML, codon::NRML, codon::BOND}};
  conversion_tuple cdn_2{codon::Codon("MA"),  {codon::STRC, codon::NRML, codon::NRML}};
  conversion_tuple cdn_1{codon::Codon("."),   {codon::BOND, codon::NRML, codon::NRML}};

  std::string cdn_3_str = std::apply(codon::build_str<FMT::cdn_BIN>, cdn_3);
  REQUIRE(cdn_3_str == "00000011!11100111");
  std::string cdn_2_str = std::apply(codon::build_str<FMT::cdn_BIN>, cdn_2);
  REQUIRE(cdn_3_str == "00010000!10001000");
  std::string cdn_1_str = std::apply(codon::build_str<FMT::cdn_BIN>, cdn_1);
  REQUIRE(cdn_3_str == "00110000!01000000");

  std::array<conversion_tuple, 8> failing{
    // empty base building VOID
    conversion_tuple{codon::Codon(), codon::Codon()},
    // meta fail
    conversion_tuple{codon::Codon("AG"), codon::Codon("TCT")}
  };
  for (const auto&[cdn, meta]: failing) {
    REQUIRE_THROWS(codon::build_str<FMT::cdn_BIN>(cdn, meta));
  }
}

void func_find_max_occurence(){
  std::array<codon::Codon, 4> cdn_arr{
    codon::Codon{"AGT"},
    codon::Codon{"AT"},
    codon::Codon{"ACA"},
    codon::Codon{"AGT"}
  };
  auto result = codon::find_max_occurence(cdn_arr);
  REQUIRE(*result == codon::Codon{"AGT"});

  std::vector<codon::Codon> cdn_vec{
    codon::Codon{"TTT"}
  };
  result = codon::find_max_occurence(cdn_vec);
  REQUIRE(*result == codon::Codon{"TTT"});

  std::span<codon::Codon, 4> cdn_span{cdn_arr};
  result = codon::find_max_occurence(cdn_span);
  REQUIRE(*result == codon::Codon{"AGT"});

  auto cdn_subspan = cdn_span.subspan<1>();
  result = codon::find_max_occurence(cdn_subspan);
  REQUIRE(result == std::nullopt);
}

void func_decay_wild(){
  std::vector<codon::Codon> result{};
  auto inserter = std::back_inserter(result);

  codon::decay_wild(codon::Codon("AGT"), codon::Codon(), inserter);
  REQUIRE(result.size() == 1);
  REQUIRE(result.front() == codon::Codon("AGT"));
  result.clear();

  codon::decay_wild({"CAN"}, {codon::NRML, codon::NRML, codon::BOND}, inserter);
  std::vector<codon::Codon> expected{
    codon::Codon{"CAA"},
    codon::Codon{"CAG"},
    codon::Codon{"CAC"},
    codon::Codon{"CAT"}};
  REQUIRE(result.size() == expected.size());
  REQUIRE_THAT(result, Catch::Matchers::UnorderedRangeEquals(expected));
  result.clear();

  codon::decay_wild({"SRH"}, {codon::BOND, codon::STRC, codon::XCLD}, inserter);
  expected = {
    codon::Codon{"CAA"},
    codon::Codon{"GAA"},
    codon::Codon{"CGA"},
    codon::Codon{"GGA"},

    codon::Codon{"CAC"},
    codon::Codon{"GAC"},
    codon::Codon{"CGC"},
    codon::Codon{"GGC"},

    codon::Codon{"CAT"},
    codon::Codon{"GAT"},
    codon::Codon{"CGT"},
    codon::Codon{"GGT"}
  };
  REQUIRE(result.size() == expected.size());
  REQUIRE_THAT(result, Catch::Matchers::UnorderedRangeEquals(expected));
}

auto inline test_converter = [](const int& init, const char& conv, auto out){
  for(int i{0}; i<3; ++i) {
    *out++ = init + static_cast<int>(conv)*i;
  }
};

void func_convert() {
  using namespace codon;
  constexpr std::array<int, 3> expected_int{1, 100, 199};
  char conversion_v{'c'}; //0x63
  int init{1};
  auto result_int = convert<std::array<int, 3>>(init, conversion_v, test_converter);
  REQUIRE(result_int == expected_int);

  std::vector<Codon> expected_cdn_vec{
    Codon{"AAT"},
    Codon{"AGT"},
    Codon{"ACT"},
    Codon{"ATT"},
  };
  Codon cdn{"ANT"};
  Codon meta{"ANT", treat_as::META};
  auto result_cdn_vec = convert(cdn, meta, decay_wild, expected_cdn_vec.size());
  REQUIRE_THAT(result_cdn_vec, Catch::Matchers::UnorderedRangeEquals(expected_cdn_vec));

  using result_t = std::array<codon::Codon, 18>;
  result_t expected_cdn_arr{
    Codon{"AGA"}, Codon{"CGA"},
    Codon{"AGG"}, Codon{"CGG"},
    Codon{"AGC"}, Codon{"CGC"},
    Codon{"ACA"}, Codon{"CCA"},
    Codon{"ACG"}, Codon{"CCG"},
    Codon{"ACC"}, Codon{"CCC"},
    Codon{"ATA"}, Codon{"CTA"},
    Codon{"ATG"}, Codon{"CTG"},
    Codon{"ATC"}, Codon{"CTC"},
  };
  cdn = Codon{"MBV"};
  meta = Codon{"MBV", treat_as::META};
  auto result_cdn_arr = convert<result_t>(cdn, meta, codon::decay_wild);
  REQUIRE_THAT(result_cdn_arr, Catch::Matchers::UnorderedRangeEquals(expected_cdn_arr));
}
