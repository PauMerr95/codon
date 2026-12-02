#include <cstddef>
#include <cstdint>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <io.h>
#include <format>
#include <ios>
#include <stdexcept>
#include <string_view>

using namespace codon::io;

CodonIOError::CodonIOError(std::string_view what,
                           std::uint64_t byte_offset,
                           std::uint64_t line)
  : std::runtime_error(std::format(
      "CDN_IO: Error on line '{}' with byte_offset '{}':\n{}",
      line, byte_offset, what)),
    byte_offset_(byte_offset),
    line_(line) {}

FileSource::FileSource(const std::filesystem::path& path)
  : size_{std::filesystem::file_size(path)} {
  file_.open(path, std::ios::binary);
  if (!file_.is_open())
    throw CodonIOError("FileSource could not be opened.");
};

std::size_t FileSource::read(std::span<std::byte> buf) {
  if (buf.empty()) return 0;
  file_.read(reinterpret_cast<char*>(buf.data()),
             buf.size());
  const auto n = static_cast<std::size_t>(file_.gcount());
  if (file_.bad())
    throw CodonIOError("FileSource IO Error on read.");
  file_.clear();
  pos_ += n;
  return n;
}

void FileSource::seek(std::uint64_t offset) {
  if (offset > size_)
    throw CodonIOError("FileSource::seek out of ranges - extends past end of file.");
  file_.clear();
  file_.seekg(static_cast<std::streamoff>(offset), std::ios::beg);
  if (!file_)
    throw CodonIOError("Filesource: ifstream::seekg() failed.");
  pos_ = offset;
}



