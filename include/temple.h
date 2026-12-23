#pragma once

#include <algorithm>
#include <concepts>
#include <functional>
#include <iterator>
#include <optional>
#include <ranges>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include "cdn_errors.h"
#include "codon.h"

template <>
struct std::hash<codon::Codon> {
  std::size_t operator()(const codon::Codon& cdn) const noexcept {
    return cdn.to_bin().to_ullong();
  }
};

namespace codon {

template <typename T>
concept Hashable = requires(const T& key) {
  { std::hash<T>{}(key) } -> std::convertible_to<std::size_t>;
};

template <typename C>
concept reservable =
    requires(C& container, std::size_t n) { container.reserve(n); };

template <typename C>
concept back_insertable = std::default_initializable<C> &&
                          requires(C& container, typename C::value_type v) {
                            container.push_back(std::move(v));
                          };

template <typename C>
concept fixed_writable =
    !back_insertable<C> && std::default_initializable<C> &&
    std::ranges::output_range<C, std::ranges::range_value_t<C>>;

// ===========================function and class
// templates====================================
template <typename C>
constexpr auto output_iterator_for(C& c) {
  if constexpr (back_insertable<C>)
    return std::back_insert_iterator(c);
  else
    return std::ranges::begin(c);
}
template <typename C>
using output_iterator_for_t = decltype(output_iterator_for(std::declval<C&>()));

template <typename Container = void, typename T, typename M, typename F,
          typename Out = std::conditional_t<std::is_void_v<Container>,
                                            std::vector<T>, Container>>
  requires(back_insertable<Out> || fixed_writable<Out>) &&
          std::invocable<F, const T&, const M&, output_iterator_for_t<Out>>
[[nodiscard]] Out convert(const T& base, const M& matrix, F&& fn,
                          std::size_t reserve_hint = 0) {
  Out out{};
  if constexpr (reservable<Out>) {
    if (reserve_hint > 0) out.reserve(reserve_hint);
  }
  std::invoke(std::forward<F>(fn), base, matrix, output_iterator_for(out));
  return out;
}

auto inline decay_wild = [](const Codon& cdn, const Codon& meta, auto out) {
  std::vector<std::vector<base>> matrix;
  matrix.reserve(cdn.length());
  for (shift sh{shift::ZERO}; sh < cdn.length();
       sh = static_cast<shift>(sh + 1)) {
    matrix.emplace_back(codon::variants(cdn.get_base(sh), meta.get_meta(sh)));
  }
  std::vector<Codon> combinations{};
  for (int row{0}; row < matrix.size(); row++) {
    int col_n = matrix[row].size();
    if (!row) {
      for (int col{0}; col < col_n; col++) {
        combinations.emplace_back(Codon{matrix[row][col]});
      }
    } else {
      combinations.reserve(combinations.size() * col_n);
      int len = static_cast<int>(combinations.size());
      for (int i{0}; i < col_n - 1; i++) {
        // extend by col_n - 1
        combinations.insert(combinations.end(), combinations.begin(),
                            combinations.begin() + len);
      }
      for (int i{0}; i < col_n; i++) {
        std::for_each(combinations.begin() + i * len,
                      combinations.begin() + i * len + len,
                      [&](Codon& cdn) { cdn.insert_right(matrix[row][i]); });
      }
    }
  }
  for (Codon& cdn : combinations) *out++ = cdn;
};

template <std::ranges::input_range R>
  requires std::regular<std::ranges::range_value_t<R>> &&
           codon::Hashable<std::ranges::range_value_t<R>>
std::optional<std::ranges::range_value_t<R>> find_max_occurence(
    const R& container) {
  using T = std::ranges::range_value_t<R>;
  std::unordered_map<T, int> found;
  for (const T& unit : container) found[unit]++;
  int max_occ{0};
  T max_unit{};
  bool multiple_max{false};
  for (const auto& [unit, occ] : found) {
    if (occ > max_occ) {
      max_occ = occ;
      max_unit = unit;
      multiple_max = false;
    } else if (occ == max_occ) {
      multiple_max = true;
    }
  }
  if (multiple_max || max_occ == 0) return std::nullopt;
  return max_unit;
}

template <IO_FORMAT fmt>
std::string inline build_str(Codon cdn, Codon meta = Codon()) {
  if (cdn.is_empty())
    throw std::runtime_error(
        std::format("CDN_ERROR: build_str<{}>(codon, meta)\n"
                    "Received empty codon to build from.\n"
                    "codon: '{}' | meta: '{}'",
                    enum_to_strv(fmt), cdn.to_bin().to_string(),
                    meta.to_bin().to_string()));
  if (!meta.is_meta())
    throw std::runtime_error(
        std::format("CDN_ERROR: build_str<{}>(codon, meta)\n"
                    "Received invalid meta codon. Meta and codon might have "
                    "been passed in the wrong order\n"
                    "codon: '{}' | meta: '{}'",
                    enum_to_strv(fmt), cdn.to_bin().to_string(),
                    meta.to_bin().to_string()));

  // skipping meta != VOID check because this would take a different path in
  // Seq::to_string();
  if constexpr (fmt == cdn_BIN) {
    return std::format("{}!{}", meta.to_bin().to_string(),
                       cdn.to_bin().to_string());
  }
  if constexpr (fmt == cdn_NUM) {
    return std::format("{}!{}", meta.to_int(), cdn.to_int());
  }
  if constexpr (fmt == cdn_ASCII) {
    return std::format("{}!{}", meta.to_ascii(), cdn.to_ascii());
  }

  if constexpr (fmt == fna_PROT_w) {
    if (!cdn.is_full())
      throw CodonError(errc::CDN, "build_str<fna_PROT_w>",
                       "Received incomplete Codon to turn into protein.");
    std::vector<Codon> canidates = convert(cdn, meta, decay_wild);
    auto views_str = std::views::transform(
        canidates, [](const Codon& cdn) { return cdn.to_strv(fmt); });
    std::optional<std::string_view> most_common = find_max_occurence(views_str);

    if (most_common) return std::string{*most_common};
    throw std::runtime_error(std::format(
        "CDN_ERROR: build_str<fna_PROT_w>(Codon: {}, Meta: {}) failed\n"
        "Resulting candidates for wildcards cannot be narrowed down.",
        cdn.to_bin().to_string(), meta.to_bin().to_string()));
  }

  if constexpr (fmt == fna_PROT) {
    if (!cdn.is_full())
      throw CodonError(errc::CDN, "build_str<fna_PROT_w>",
                       "Received incomplete Codon to turn into protein.");
    std::vector<Codon> canidates = convert(cdn, meta, decay_wild);
    auto views_char = std::views::transform(
        canidates, [](const Codon& cdn) { return cdn.to_prot(); });
    std::optional<char> most_common = find_max_occurence(views_char);

    if (most_common) return std::string{*most_common};
    throw std::runtime_error(std::format(
        "CDN_ERROR: build_str<fna_PROT>(Codon: {}, Meta: {}) failed\n"
        "Resulting candidates for wildcards cannot be narrowed down.",
        cdn.to_bin().to_string(), meta.to_bin().to_string()));
  }

  if constexpr (fmt == fna_DNA || fmt == fna_RNA) {
    shift max_sh{static_cast<shift>(cdn.length())};
    std::string tmp;
    tmp.reserve(cdn.length());
    for (shift sh{shift::ZERO}; sh < max_sh; sh = static_cast<shift>(sh + 1)) {
      meta_base mb{meta.get_meta(sh)};
      base b{cdn.get_base(sh)};
      switch (mb) {
        case meta_base::NRML: {
          switch (b) {
            case base::A:
              tmp.push_back('A');
              break;
            case base::G:
              tmp.push_back('G');
              break;
            case base::C:
              tmp.push_back('C');
              break;
            case base::T: {
              if constexpr (fmt == fna_RNA) {
                tmp.push_back('U');
                break;
              } else {
                tmp.push_back('T');
                break;
              }
            }
          };
          break;
        };
        case meta_base::XCLD: {
          switch (b) {
            case base::B:
              tmp.push_back('B');
              break;
            case base::H:
              tmp.push_back('H');
              break;
            case base::D:
              tmp.push_back('D');
              break;
            case base::V:
              tmp.push_back('V');
              break;
          };
          break;
        };
        case meta_base::STRC: {
          switch (b) {
            case base::R:
              tmp.push_back('R');
              break;
            case base::K:
              tmp.push_back('K');
              break;
            case base::M:
              tmp.push_back('M');
              break;
            case base::Y:
              tmp.push_back('Y');
              break;
          };
          break;
        };
        case meta_base::BOND: {
          switch (b) {
            case base::_:
              tmp.push_back('.');
              break;
            case base::S:
              tmp.push_back('S');
              break;
            case base::W:
              tmp.push_back('W');
              break;
            case base::N:
              tmp.push_back('N');
              break;
          };
          break;
        };
      }
    }
    return tmp;
  }  // end of "if constexpr (fmt == fna_DNA || fmt == fna_RNA)"
}  // build_str template end

namespace util {
struct empty_t {
  constexpr bool operator==(const empty_t&) const = default;
  constexpr auto operator<=>(const empty_t&) const = default;
};
inline constexpr Codon VOID{};
}  // namespace util

}  // namespace codon
