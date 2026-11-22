#include "internal.hpp"

#include <algorithm>
#include <stdexcept>

namespace projectmir {
namespace {
constexpr std::size_t type_count = 6;

std::size_t type_index(RectangleType type) {
    const auto index = static_cast<std::size_t>(type);
    if (index >= type_count) throw std::invalid_argument("unknown rectangle type");
    return index;
}

detail::TypeMask selected_types(const SolverOptions& options) {
    detail::TypeMask selected{};
    for (RectangleType type : options.enabled_types) selected[type_index(type)] = true;
    return selected;
}

SolverOptions only_type(SolverOptions options, RectangleType type) {
    (void)type_index(type);
    options.enabled_types = {type};
    return options;
}

// Every public entry point runs the one exact solver. Classification, ranking
// and per-type deduplication are exact; only the returned values are doubles.
detail::MaintainedSearchResult search(const Polygon& polygon, const SolverOptions& options,
                                      bool collect) {
    return detail::maintained_search(polygon, selected_types(options), collect,
                                     options.paper_breaking_configurations);
}

std::vector<ExtremalRectangle> flatten(detail::MaintainedSearchResult& result) {
    std::vector<ExtremalRectangle> candidates;
    for (auto& bucket : result.candidates)
        candidates.insert(candidates.end(), std::make_move_iterator(bucket.begin()),
                          std::make_move_iterator(bucket.end()));
    return candidates;
}

TypeSearchProfile type_summary(const detail::MaintainedSearchResult& result, std::size_t index) {
    TypeSearchProfile profile;
    profile.type = static_cast<RectangleType>(index);
    profile.statistics.matching_candidates = result.matching[index];
    profile.statistics.unique_candidates = result.candidates[index].size();
    profile.found = !result.candidates[index].empty();
    if (profile.found) profile.largest_area = result.candidates[index].front().rectangle.area;
    return profile;
}

TypeSearchProfile isolated_profile(const Polygon& polygon, RectangleType type,
                                   const SolverOptions& options) {
    auto result = search(polygon, only_type(options, type), true);
    auto profile = type_summary(result, type_index(type));
    profile.statistics = result.statistics;
    return profile;
}
} // namespace

std::string_view type_name(RectangleType type) {
    switch (type) {
        case RectangleType::A: return "A"; case RectangleType::B: return "B";
        case RectangleType::C: return "C"; case RectangleType::D: return "D";
        case RectangleType::E: return "E"; case RectangleType::F: return "F";
    }
    return "";
}

std::optional<RectangleSolution> find_largest_rectangle(
        const Polygon& polygon, const SolverOptions& options) {
    return search(polygon, options, false).best;
}

std::optional<Rectangle> largest_rectangle(const Polygon& polygon, const SolverOptions& options) {
    const auto solution = find_largest_rectangle(polygon, options);
    return solution ? std::optional<Rectangle>(solution->rectangle) : std::nullopt;
}

std::optional<Rectangle> largest_type_a(const Polygon& p, const SolverOptions& o) {
    return largest_rectangle(p, only_type(o, RectangleType::A));
}
std::optional<Rectangle> largest_type_b(const Polygon& p, const SolverOptions& o) {
    return largest_rectangle(p, only_type(o, RectangleType::B));
}
std::optional<Rectangle> largest_type_c(const Polygon& p, const SolverOptions& o) {
    return largest_rectangle(p, only_type(o, RectangleType::C));
}
std::optional<Rectangle> largest_type_d(const Polygon& p, const SolverOptions& o) {
    return largest_rectangle(p, only_type(o, RectangleType::D));
}
std::optional<Rectangle> largest_type_e(const Polygon& p, const SolverOptions& o) {
    return largest_rectangle(p, only_type(o, RectangleType::E));
}
std::optional<Rectangle> largest_type_f(const Polygon& p, const SolverOptions& o) {
    return largest_rectangle(p, only_type(o, RectangleType::F));
}

std::vector<ExtremalRectangle> extremal_rectangles(
        const Polygon& polygon, const SolverOptions& options) {
    auto result = search(polygon, options, true);
    return flatten(result);
}

std::vector<ExtremalRectangle> extremal_rectangles_of_type(
        const Polygon& polygon, RectangleType type, const SolverOptions& options) {
    return extremal_rectangles(polygon, only_type(options, type));
}

std::optional<ExtremalRectangle> largest_rectangle_of_type(
        const Polygon& polygon, RectangleType type, const SolverOptions& options) {
    auto candidates = extremal_rectangles_of_type(polygon, type, options);
    if (candidates.empty()) return std::nullopt;
    return std::move(candidates.front());
}

std::vector<ExtremalRectangle> largest_rectangles_by_type(
        const Polygon& polygon, const SolverOptions& options) {
    auto result = search(polygon, options, true);
    std::vector<ExtremalRectangle> largest;
    for (auto& bucket : result.candidates)
        if (!bucket.empty()) largest.push_back(std::move(bucket.front()));
    return largest;
}

TypeSearchProfile profile_rectangle_search_of_type(
        const Polygon& polygon, RectangleType type, const SolverOptions& options) {
    return isolated_profile(polygon, type, only_type(options, type));
}

std::vector<TypeSearchProfile> profile_rectangle_search(
        const Polygon& polygon, const SolverOptions& options) {
    const auto selected = selected_types(options);
    std::vector<TypeSearchProfile> result;
    // Explicit experiment API: measure each selected type in isolation. Normal
    // solving/inspection and the combined profiler never take this path.
    for (std::size_t i = 0; i < type_count; ++i) if (selected[i])
        result.push_back(isolated_profile(polygon, static_cast<RectangleType>(i), options));
    return result;
}

CombinedSearchProfile profile_combined_rectangle_search(
        const Polygon& polygon, const SolverOptions& options) {
    const auto selected = selected_types(options);
    auto result = search(polygon, options, true);
    CombinedSearchProfile profile;
    profile.statistics = result.statistics;
    for (std::size_t i = 0; i < type_count; ++i) if (selected[i])
        profile.types.push_back(type_summary(result, i));
    return profile;
}
} // namespace projectmir
