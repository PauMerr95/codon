#include "catch2/catch_test_macros.hpp"
#include "codon_io.h"
#include "testing.h"
#include "cdn_errors.h"

#include <array>
#include <cstddef>

#include <filesystem>
#include <ios>
#include <string>
#include <string_view>
#include <type_traits>

using namespace codon::io;
namespace fs = std::filesystem;

constexpr std::string_view test_seq = test::constants::EcoliK12_recA_dna;

test::Result test::io_main_test() {
  return test::test_io_FileSource();
}

class TempFile {
  fs::path path_;

  public:
  explicit TempFile(std::string_view contents) {
    static std::uint64_t counter = 0;
    path_ = fs::temp_directory_path() /
      ("codon_io_test_" + std::to_string(counter) + ".bin");
    std::ofstream out(path_, std::ios::binary | std::ios::trunc);
    out.write(contents.data(), static_cast<std::streamsize>(contents.size()));
  }
  ~TempFile() {
    std::error_code ec;
    fs::remove(path_, ec);
  }
  TempFile(const TempFile&) = delete;
  TempFile& operator=(const TempFile&) = delete;

  const fs::path& path() const noexcept {return path_;}
};

std::string drain(FileSource& src, std::size_t buf_size = 4) {
  std::string out;
  std::vector<std::byte> buf(buf_size);
  while (std::size_t n = src.read(buf)) {
    out.append(reinterpret_cast<const char*>(buf.data()), n);
  }
  return out;
}

test::Result test::test_io_FileSource() {

  // COMPILE TIME VERIFICATION
  static_assert(codon::io::ByteSource<FileSource>);
  static_assert(codon::io::SeekableByteSource<FileSource>);
  static_assert(!std::is_copy_constructible_v<FileSource>);
  static_assert(std::is_move_constructible_v<FileSource>);

  SECTION("FileSource - Empty file report EOF immediately") {
    TempFile f{""};
    FileSource src{f.path()};
    std::array<std::byte, 8> buf{};
    CHECK(src.size() == 0);
    CHECK(src.read(buf) == 0);
    CHECK(src.tell() == 0);
  }
  SECTION("FileSource - buffer > file: empties until EOF"){
    TempFile f{"AGCT"};
    FileSource src{f.path()};
    std::array<std::byte, 8> buf{};
    REQUIRE(src.read(buf) == 4);
    CHECK(std::string_view{reinterpret_cast<const char*>(buf.data()), 4} == "AGCT");
    CHECK(src.tell() == 4);
    CHECK(src.read(buf) == 0);
    CHECK(src.read(buf) == 0); // double to be sure its not an error
  }
  SECTION("FileSource - buffer << file: split and correctly put back together") {
    TempFile f{test_seq};
    FileSource src{f.path()};
    CHECK(src.size() == test_seq.size());
    CHECK(drain(src, 3) == test_seq);
    CHECK(src.tell() == test_seq.size());
  }
  SECTION("FileSource - tell returns position correctly") {
    TempFile f{test_seq};
    FileSource src{f.path()};
    std::array<std::byte, 120> buf{};
    std::uint64_t expected = 0;
    while (std::size_t n = src.read(buf)) {
      expected += n;
      CHECK(expected == src.tell());
    }
    REQUIRE(expected == test_seq.size());
  }
  SECTION("FileSource - binary data remains unchanged(NUL and \\r\\n)") {
    // Testing NULL Terminator and newline characters
    const std::string binary{"\x00\r\n\xff\x1a\n\r", 7};
    TempFile f{binary};
    FileSource src{f.path()};
    CHECK(src.size() == binary.size());
    CHECK(drain(src) == binary);
  }

  TempFile f{test_seq};
  FileSource src{f.path()};

  SECTION("FileSource - multi seek") {
    src.seek(50);
    CHECK(src.tell() == 50);
    CHECK(drain(src) == test_seq.substr(50));
    src.seek(30);
    CHECK(src.tell() == 30);
    CHECK(drain(src) == test_seq.substr(30));
    src.seek(1000);
    CHECK(src.tell() == 1000);
    CHECK(drain(src) == test_seq.substr(1000));
  }
  SECTION("FileSource - seek after hitting EOF") {
    CHECK(drain(src) == test_seq);
    src.seek(0);
    CHECK(src.tell() == 0);
    CHECK(drain(src) == test_seq);
  }
  SECTION("FileSource - seeking and reading EOF is allowed but does nothing") {
    src.seek(src.size());
    CHECK(src.tell() == src.size());
    std::array<std::byte, 4> buf{};
    CHECK(src.read(buf) == 0); // returns nothing
    CHECK(src.tell() == src.size());
  }
  SECTION("FileSource - seek past EOF throws CodonIOError") {
    REQUIRE_THROWS_AS(src.seek(src.size()+1), codon::CodonIOError);
  }
  return Result::Pass;
}
