#include <projectmir/rectangles.hpp>
#include <projectmir/paper_structures.hpp>

int main() {
    const projectmir::Polygon polygon{{{0, 0}, {6, 0}, {6, 4}, {0, 4}}, {}};
    const auto result=projectmir::find_largest_rectangle(polygon);
    const projectmir::paper::EventMap events(polygon,1e-9);
    const auto triangle=projectmir::find_largest_rectangle({{{0,0},{6,0},{1,4}},{}});
    return result && result->rectangle.area==24.0 && events.reflex_vertices().empty() &&
           triangle && triangle->rectangle.area==6 ? 0 : 1;
}
