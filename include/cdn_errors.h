#pragma once

#include <cstddef>
#include <format>
#include <stdexcept>
#include <cstdint>
#include <string_view>

namespace codon {

enum class errc {
  CDN,
  SEQ,
  ITR,
  IO,
  UB
};

constexpr std::string_view enum_to_strv(const errc& error_code) {
  switch (error_code) {
    case errc::CDN: return "Codon_Error";
    case errc::SEQ: return "Seq_Error";
    case errc::ITR: return "Iterator_Error";
    case errc::IO:  return "IO_Error";
    default: return "Undefined_Behaviour";
  }
}

class CodonError: std::runtime_error {
  errc error_code{errc::UB};
  public:
  CodonError(errc code, std::string_view fn_name, std::string_view what)
    : error_code(code), std::runtime_error(std::format(
          "{} in {}:\n{}",
          enum_to_strv(code),
          fn_name, what)) {}
  errc code() const noexcept {return error_code;};
};


//Specialised CodonError of type err::IO with additional information
//for byte_offset and line where failure appeared.
class CodonIOError : public CodonError {
  std::uint64_t byte_offset_;
  std::uint64_t line_;

public:
  CodonIOError(std::string_view what,
               std::string_view fn_name,
               std::uint64_t byte_offset = 0, std::uint64_t line = 0):
    byte_offset_{byte_offset}, line_{line},
    CodonError{errc::IO, fn_name, what} {};

  std::uint64_t byte_offset() const noexcept {return byte_offset_;};
  std::uint64_t line() const noexcept {return line_;}
};

//Specialised CodonError of type err::SEQ with additional information
//for offset where failure appeared.
class CodonSeqError : public CodonError {
  std::size_t offset_;

  public:
  CodonSeqError(std::string_view what,
                std::string_view fn_name,
                std::size_t offset):
    offset_{offset}, CodonError(errc::SEQ, fn_name, what){}
  std::size_t offset() const noexcept {return offset_;};
};

} // namespace codon
