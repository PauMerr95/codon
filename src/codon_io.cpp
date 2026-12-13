#include <cstddef>
#include <cstdint>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <ios>

#include "codon_io.h"
#include "cdn_errors.h"

using namespace codon::io;

FileSource::FileSource(const std::filesystem::path& path)
  : size_{std::filesystem::file_size(path)} {
  file_.open(path, std::ios::binary);
  if (!file_.is_open())
    throw codon::CodonIOError("FileSource()", "FileSource could not be opened.");
};

std::size_t FileSource::read(std::span<std::byte> buf) {
  if (buf.empty()) return 0;
  file_.read(reinterpret_cast<char*>(buf.data()),
             buf.size());
  const auto n = static_cast<std::size_t>(file_.gcount());
  if (file_.bad())
    throw codon::CodonIOError("FileSource::read(span<byte>)", "FileSource IO Error on read");
  file_.clear();
  pos_ += n;
  return n;
}

void FileSource::seek(std::uint64_t offset) {
  if (offset > size_)
    throw codon::CodonIOError("FileSource::seek(uint64)", "Seeking goal extends past end of file.");
  file_.clear();
  file_.seekg(static_cast<std::streamoff>(offset), std::ios::beg);
  if (!file_)
    throw codon::CodonIOError("FileSource::seek(uint64)", "ifstream::seekg() failed.");
  pos_ = offset;
}



