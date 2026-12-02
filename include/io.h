#pragma once

#include <concepts>
#include <cstddef>
// #include <cstdint>
// #include <filesystem>
// #include <iterator>
// #include <optional>
// #include <ranges>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>
//#include <stdexcept>
//#include <string>
//#include <string_view>

// Header for IO operations

namespace codon {
  namespace io {

// INFO: STREAMERS

template <class S>
concept ByteSource = requires (S s, std::span<std::byte> buf) {
  { s.read(buf) } -> std::same_as<std::size_t>;
  { s.seekable() } -> std::same_as<bool>;
};

template <class S>
concept SeekableByteSource = ByteSource<S> && requires (S s, std::uint64_t offset) {
  { s.seek(offset) } -> std::same_as<void>;
  { s.tell() } -> std::same_as<std::uint64_t>;
  { s.size() } -> std::same_as<std::uint64_t>;
};

class FileSource {
  std::ifstream file_;
  std::uint64_t size_ = 0;
  std::uint64_t pos_ = 0;

public:
  // Initiliases the FileSource and the underlying ifstream
  explicit FileSource(const std::filesystem::path& path);

  // Reads into the buffer and number of read bytes
  std::size_t read(std::span<std::byte> buffer);
  bool seekable() const noexcept { return true; }
  void seek(std::uint64_t offset);
  std::uint64_t tell() const {return pos_;};
  std::uint64_t size() const {return size_;};
};

class RecordInfo {
  std::string _name;
  std::string _comment;
  std::optional<std::uint64_t> _len_bases;

public:
  std::string_view get_name() const {return _name;}
  void set_name(std::string_view new_name) {_name = new_name;}
  void append_name(std::string_view extension) {_name.append(extension);}
  void clear_name() {_name = "";};

  std::string_view get_comment() const {return _comment;}
  void set_comment(std::string_view new_comment) {_comment = new_comment;}
  void append_comment(std::string_view extension) {_comment.append(extension);}
  void clear_comment() {_comment = "";};

  std::optional<std::uint64_t> get_len() const {return _len_bases;}
};

struct WildcardRun {
  std::uint32_t begin;
  std::uint32_t end;
};


struct BaseChunk {
  std::uint32_t base_count;
  std::uint32_t chunk_id;
  std::span<std::uint64_t> chunk;
  std::span<WildcardRun> wc_runs = {};
};

class CodonIOError : public std::runtime_error {
  std::uint64_t byte_offset_;
  std::uint64_t line_;

public:
  CodonIOError(std::string_view what, std::uint64_t byte_offset = 0, std::uint64_t line = 0);
  std::uint64_t byte_offset() const noexcept {return byte_offset_;};
  std::uint64_t line() const noexcept {return line_;}
};

// INFO: READERS
/*
template <class R>
concept SequenceReader = requires (R r) {
  { r.next_record() } -> std::same_as<bool>;
  { r.info() } -> std::same_as<const RecordInfo&>;
  { r.next_chunk() } -> std::same_as<std::optional<BaseChunk>>;
};

struct ReaderOptions {
  std::size_t chunk_bases = 1u << 20;
  bool keep_first_chunk = true;
};

template <ByteSource Src>
class FastaReader {
public:
  explicit FastaReader(Src source, ReaderOptions opts = {});
  bool next_record();
  const RecordInfo& info() const noexcept;
  std::optional<BaseChunk> next_chunk;
};

template<SeekableByteSource Src>
class MetaLookup {
  explicit MetaLookup(Src source);
};

template <SeekableByteSource BaseSrc, SeekableByteSource MetaSrc = BaseSrc>
class CodonReader {
  std::optional<MetaLookup<MetaSrc>> meta = std::nullopt;

public:
  explicit CodonReader(BaseSrc source, ReaderOptions opts = {});
  bool next_record();
  const RecordInfo& info() const noexcept;
  std::optional<BaseChunk> next_chunk;

  void seek_base(std::uint64_t position);
  std::uint32_t cdn_fingerprint();
  bool is_wild() const noexcept { return meta != std::nullopt;}
};

// INFO: WRITERS

class CodonWriter {
public:
  explicit CodonWriter(const std::filesystem::path& data_path);
  void write_meta_header(std::uint32_t meta_fingerprint, std::uint32_t base_length);
  void write_information(std::string_view name, std::string_view comment);
  void write_bases(const BaseChunk& chunk);
  void finish();
};

template <SequenceReader R, class W>
void convert(R& reader, W& writer);

// INFO: Range adapters

// Single Input range
template<SequenceReader R>
class symbol_view : public std::ranges::view_interface<symbol_view<R>> {
public:
  class iterator;
  explicit symbol_view(R& reader);
  iterator begin();
  std::default_sentinel_t end() const noexcept;
};

enum class Frame: std::uint8_t { F0, F1, F2 };

// Rolling codon view
template<SequenceReader R>
class codon_view : public std::ranges::view_interface<codon_view<R>> {
public:
  class iterator;
  codon_view(R& reader, Frame frame);
  iterator begin();
  std::default_sentinel_t end() const noexcept;
};

// Might be used like so:
// CdnReader cr{"chromosome.bcdn"}
// cr.next_record();
// for (Codon c : codon_view{rd, Frame::F2}
//              | std::views::take(1000)) { ... }

*/
  } // namespace codon::io
} // namespace codon
