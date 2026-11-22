#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <string_view>
#include <vector>

namespace projectmir {

struct Point {
    double x{};
    double y{};
};

using Ring = std::vector<Point>;

struct Polygon {
    Ring outer;
    std::vector<Ring> holes;
};

struct Rectangle {
    std::array<Point, 4> corners{}; // counter-clockwise, no repeated closure
    double area{};
};

enum class RectangleType { A, B, C, D, E, F };

enum class ContactKind {
    corner_on_boundary,
    corner_at_convex_vertex,
    side_at_reflex_vertex
};

// `rectangle_index` is a corner index for corner contacts and the starting
// corner of a side for side contacts. Ring 0 is the outer boundary; ring r>0
// is hole r-1. `boundary_index` is an edge index for corner_on_boundary and a
// vertex index for the two vertex-contact kinds.
struct RectangleContact {
    ContactKind kind{};
    std::size_t rectangle_index{};
    std::size_t ring{};
    std::size_t boundary_index{};
    Point point{};
};

struct ExtremalRectangle {
    Rectangle rectangle{};
    RectangleType type{};
    std::vector<RectangleContact> contacts;
};

// The winning rectangle together with the paper contact class that produced
// it.  Keeping this separate from Rectangle preserves the small geometry type
// used by each of the six core algorithms.
struct RectangleSolution {
    Rectangle rectangle{};
    RectangleType type{};
};

// The solver is exact: every predicate, event and ranking uses exact
// arithmetic on the supplied binary coordinates; only returned values are
// rounded to double. Input must be a hole-free simple polygon with no three
// vertices collinear after normalization; other input raises
// std::invalid_argument rather than returning an unverified answer.
struct SolverOptions {
    // Select reported contact classes; B--F share candidate generation.
    // Tied results use A--F order, and duplicate selections are ignored.
    // Empty means no search. Explicit single-type functions override this set.
    std::vector<RectangleType> enabled_types = {
        RectangleType::A, RectangleType::B, RectangleType::C,
        RectangleType::D, RectangleType::E, RectangleType::F};
    // Test mode, off by default: scan only the breaking configurations drawn
    // in the source paper's Figure 2 (with mirror images) instead of every
    // vertex/side and corner/edge incidence. Used to compare the two scans;
    // the default superset does not rely on that figure being complete.
    bool paper_breaking_configurations = false;
};

// Deterministic work counters for experiments. `event_count` counts processed
// staircase event batches and `staircase_snapshots` initial frontier builds.
struct SearchStatistics {
    std::size_t vertex_count{};
    std::size_t reflex_vertex_count{};
    std::size_t convex_vertex_count{};
    std::size_t event_count{};
    std::size_t candidate_tests{};
    std::size_t feasible_candidates{};
    std::size_t matching_candidates{};
    std::size_t unique_candidates{};
    std::size_t staircase_snapshots{};
    double elapsed_seconds{};
    std::size_t contact_signature_evaluations{};
};

struct TypeSearchProfile {
    RectangleType type{};
    SearchStatistics statistics{};
    bool found{};
    double largest_area{};
};

// Shared work is counted once in statistics. Each type entry contains only
// matching/unique candidate counts and its result; no attribution of shared
// work or timing. unique_candidates counts (geometry, type) records.
struct CombinedSearchProfile {
    SearchStatistics statistics{};
    std::vector<TypeSearchProfile> types;
};

std::optional<Rectangle> largest_type_a(const Polygon&, const SolverOptions& = {});
std::optional<Rectangle> largest_type_b(const Polygon&, const SolverOptions& = {});
std::optional<Rectangle> largest_type_c(const Polygon&, const SolverOptions& = {});
std::optional<Rectangle> largest_type_d(const Polygon&, const SolverOptions& = {});
std::optional<Rectangle> largest_type_e(const Polygon&, const SolverOptions& = {});
std::optional<Rectangle> largest_type_f(const Polygon&, const SolverOptions& = {});
std::optional<Rectangle> largest_rectangle(const Polygon&, const SolverOptions& = {});
std::optional<RectangleSolution> find_largest_rectangle(
    const Polygon&, const SolverOptions& = {});
std::vector<ExtremalRectangle> extremal_rectangles(
    const Polygon&, const SolverOptions& = {});
std::vector<ExtremalRectangle> extremal_rectangles_of_type(
    const Polygon&, RectangleType, const SolverOptions& = {});
std::optional<ExtremalRectangle> largest_rectangle_of_type(
    const Polygon&, RectangleType, const SolverOptions& = {});
std::vector<ExtremalRectangle> largest_rectangles_by_type(
    const Polygon&, const SolverOptions& = {});
TypeSearchProfile profile_rectangle_search_of_type(
    const Polygon&, RectangleType, const SolverOptions& = {});
std::vector<TypeSearchProfile> profile_rectangle_search(
    const Polygon&, const SolverOptions& = {});
// Unlike the isolated per-type profiles above, this measures a shared pass.
CombinedSearchProfile profile_combined_rectangle_search(
    const Polygon&, const SolverOptions& = {});
std::string_view type_name(RectangleType);

} // namespace projectmir
