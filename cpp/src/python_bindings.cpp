#include "projectmir/rectangles.hpp"
#include "projectmir/paper_structures.hpp"

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py=pybind11;
using namespace projectmir;

PYBIND11_MODULE(_rectangles,m) {
    m.doc()="Maximum-area rectangle contact algorithms from Choi, Lee, and Ahn";
    py::class_<Point>(m,"Point")
        .def(py::init<double,double>()).def_readwrite("x",&Point::x).def_readwrite("y",&Point::y);
    py::class_<Polygon>(m,"Polygon")
        .def(py::init<>()).def_readwrite("outer",&Polygon::outer).def_readwrite("holes",&Polygon::holes);
    py::class_<Rectangle>(m,"Rectangle")
        .def_readonly("corners",&Rectangle::corners).def_readonly("area",&Rectangle::area);
    py::enum_<RectangleType>(m,"RectangleType")
        .value("A",RectangleType::A).value("B",RectangleType::B)
        .value("C",RectangleType::C).value("D",RectangleType::D)
        .value("E",RectangleType::E).value("F",RectangleType::F);
    py::enum_<ContactKind>(m,"ContactKind")
        .value("CORNER_ON_BOUNDARY",ContactKind::corner_on_boundary)
        .value("CORNER_AT_CONVEX_VERTEX",ContactKind::corner_at_convex_vertex)
        .value("SIDE_AT_REFLEX_VERTEX",ContactKind::side_at_reflex_vertex);
    py::class_<RectangleContact>(m,"RectangleContact")
        .def_readonly("kind",&RectangleContact::kind)
        .def_readonly("rectangle_index",&RectangleContact::rectangle_index)
        .def_readonly("ring",&RectangleContact::ring)
        .def_readonly("boundary_index",&RectangleContact::boundary_index)
        .def_readonly("point",&RectangleContact::point);
    py::class_<ExtremalRectangle>(m,"ExtremalRectangle")
        .def_readonly("rectangle",&ExtremalRectangle::rectangle)
        .def_readonly("type",&ExtremalRectangle::type)
        .def_readonly("contacts",&ExtremalRectangle::contacts);
    py::class_<RectangleSolution>(m,"RectangleSolution")
        .def_readonly("rectangle",&RectangleSolution::rectangle)
        .def_readonly("type",&RectangleSolution::type);
    py::class_<paper::VertexRef>(m,"VertexRef")
        .def(py::init<>()).def_readonly("ring",&paper::VertexRef::ring)
        .def_readonly("vertex",&paper::VertexRef::vertex);
    py::class_<paper::EdgeRef>(m,"EdgeRef")
        .def(py::init<>()).def_readonly("ring",&paper::EdgeRef::ring)
        .def_readonly("edge",&paper::EdgeRef::edge);
    py::enum_<paper::EventKind>(m,"EventKind")
        .value("STEP",paper::EventKind::step).value("RAY",paper::EventKind::ray)
        .value("SHIFT",paper::EventKind::shift)
        .value("DOUBLE_STAIRCASE",paper::EventKind::double_staircase);
    py::enum_<paper::StaircaseVertexKind>(m,"StaircaseVertexKind")
        .value("RAY_FOOT",paper::StaircaseVertexKind::ray_foot)
        .value("POLYGON_VERTEX",paper::StaircaseVertexKind::polygon_vertex)
        .value("TIP",paper::StaircaseVertexKind::tip)
        .value("HINGE",paper::StaircaseVertexKind::hinge);
    py::enum_<paper::StaircaseSegmentKind>(m,"StaircaseSegmentKind")
        .value("HORIZONTAL",paper::StaircaseSegmentKind::horizontal)
        .value("VERTICAL",paper::StaircaseSegmentKind::vertical)
        .value("OBLIQUE",paper::StaircaseSegmentKind::oblique);
    py::class_<paper::StaircaseVertex>(m,"StaircaseVertex")
        .def_readonly("point",&paper::StaircaseVertex::point)
        .def_readonly("kind",&paper::StaircaseVertex::kind)
        .def_readonly("polygon_vertex",&paper::StaircaseVertex::polygon_vertex)
        .def_readonly("is_tip",&paper::StaircaseVertex::is_tip);
    py::class_<paper::StaircaseSegment>(m,"StaircaseSegment")
        .def_readonly("from_index",&paper::StaircaseSegment::from)
        .def_readonly("to_index",&paper::StaircaseSegment::to)
        .def_readonly("kind",&paper::StaircaseSegment::kind)
        .def_readonly("boundary_edge",&paper::StaircaseSegment::boundary_edge);
    py::class_<paper::StaircaseStep>(m,"StaircaseStep")
        .def_readonly("upper_vertex",&paper::StaircaseStep::upper_vertex)
        .def_readonly("lower_vertex",&paper::StaircaseStep::lower_vertex)
        .def_readonly("oblique_edge",&paper::StaircaseStep::oblique_edge)
        .def_readonly("upper_is_tip",&paper::StaircaseStep::upper_is_tip)
        .def_readonly("lower_is_tip",&paper::StaircaseStep::lower_is_tip);
    py::class_<paper::Staircase>(m,"Staircase")
        .def_readonly("source",&paper::Staircase::source)
        .def_readonly("orientation",&paper::Staircase::orientation)
        .def_readonly("left_foot",&paper::Staircase::left_foot)
        .def_readonly("down_foot",&paper::Staircase::down_foot)
        .def_readonly("vertices",&paper::Staircase::vertices)
        .def_readonly("segments",&paper::Staircase::segments)
        .def_readonly("steps",&paper::Staircase::steps);
    py::class_<paper::DoubleStaircase>(m,"DoubleStaircase")
        .def_readonly("lower_left",&paper::DoubleStaircase::lower_left)
        .def_readonly("lower_right",&paper::DoubleStaircase::lower_right);
    py::class_<paper::Event>(m,"Event")
        .def_readonly("orientation",&paper::Event::orientation)
        .def_readonly("kind",&paper::Event::kind)
        .def_readonly("source",&paper::Event::source)
        .def_readonly("first",&paper::Event::first)
        .def_readonly("second",&paper::Event::second)
        .def_readonly("edge",&paper::Event::edge)
        .def_readonly("witness",&paper::Event::witness);
    py::class_<paper::EventMap>(m,"EventMap")
        .def(py::init<const Polygon&,double>(),py::arg("polygon"),py::arg("tolerance")=1e-9)
        .def_property_readonly("orientations",&paper::EventMap::orientations)
        .def_property_readonly("events",&paper::EventMap::events)
        .def_property_readonly("reflex_vertices",&paper::EventMap::reflex_vertices)
        .def("events_for",[](const paper::EventMap& map,std::size_t ring,std::size_t vertex) {
            auto queue=map.queue_for(paper::VertexRef{ring,vertex});
            std::vector<paper::Event> events;
            while(!queue.empty()){events.push_back(queue.top());queue.pop();}
            return events;
        },py::arg("ring"),py::arg("vertex"));
    py::class_<SolverOptions>(m,"SolverOptions")
        .def(py::init<>()).def_readwrite("enabled_types",&SolverOptions::enabled_types)
        .def_readwrite("paper_breaking_configurations",&SolverOptions::paper_breaking_configurations);
    py::class_<SearchStatistics>(m,"SearchStatistics")
        .def_readonly("vertex_count",&SearchStatistics::vertex_count)
        .def_readonly("reflex_vertex_count",&SearchStatistics::reflex_vertex_count)
        .def_readonly("convex_vertex_count",&SearchStatistics::convex_vertex_count)
        .def_readonly("event_count",&SearchStatistics::event_count)
        .def_readonly("candidate_tests",&SearchStatistics::candidate_tests)
        .def_readonly("feasible_candidates",&SearchStatistics::feasible_candidates)
        .def_readonly("contact_signature_evaluations",&SearchStatistics::contact_signature_evaluations)
        .def_readonly("matching_candidates",&SearchStatistics::matching_candidates)
        .def_readonly("unique_candidates",&SearchStatistics::unique_candidates)
        .def_readonly("staircase_snapshots",&SearchStatistics::staircase_snapshots)
        .def_readonly("elapsed_seconds",&SearchStatistics::elapsed_seconds);
    py::class_<TypeSearchProfile>(m,"TypeSearchProfile")
        .def_readonly("type",&TypeSearchProfile::type)
        .def_readonly("statistics",&TypeSearchProfile::statistics)
        .def_readonly("found",&TypeSearchProfile::found)
        .def_readonly("largest_area",&TypeSearchProfile::largest_area);
    py::class_<CombinedSearchProfile>(m,"CombinedSearchProfile")
        .def_readonly("statistics",&CombinedSearchProfile::statistics)
        .def_readonly("types",&CombinedSearchProfile::types);
    m.def("largest_type_a",&largest_type_a,py::arg("polygon"),py::arg("options")=SolverOptions{});
    m.def("largest_type_b",&largest_type_b,py::arg("polygon"),py::arg("options")=SolverOptions{});
    m.def("largest_type_c",&largest_type_c,py::arg("polygon"),py::arg("options")=SolverOptions{});
    m.def("largest_type_d",&largest_type_d,py::arg("polygon"),py::arg("options")=SolverOptions{});
    m.def("largest_type_e",&largest_type_e,py::arg("polygon"),py::arg("options")=SolverOptions{});
    m.def("largest_type_f",&largest_type_f,py::arg("polygon"),py::arg("options")=SolverOptions{});
    m.def("largest_rectangle",&largest_rectangle,py::arg("polygon"),py::arg("options")=SolverOptions{});
    m.def("find_largest_rectangle",&find_largest_rectangle,py::arg("polygon"),
          py::arg("options")=SolverOptions{});
    m.def("extremal_rectangles",&extremal_rectangles,py::arg("polygon"),
          py::arg("options")=SolverOptions{});
    m.def("extremal_rectangles_of_type",&extremal_rectangles_of_type,
          py::arg("polygon"),py::arg("type"),py::arg("options")=SolverOptions{});
    m.def("largest_rectangle_of_type",&largest_rectangle_of_type,
          py::arg("polygon"),py::arg("type"),py::arg("options")=SolverOptions{});
    m.def("largest_rectangles_by_type",&largest_rectangles_by_type,
          py::arg("polygon"),py::arg("options")=SolverOptions{});
    m.def("profile_rectangle_search_of_type",&profile_rectangle_search_of_type,
          py::arg("polygon"),py::arg("type"),py::arg("options")=SolverOptions{});
    m.def("profile_rectangle_search",&profile_rectangle_search,
          py::arg("polygon"),py::arg("options")=SolverOptions{});
    m.def("profile_combined_rectangle_search",&profile_combined_rectangle_search,
          py::arg("polygon"),py::arg("options")=SolverOptions{});
    m.def("staircase",py::overload_cast<const Polygon&,Point,double,double>(&paper::staircase),
          py::arg("polygon"),py::arg("source"),
          py::arg("orientation"),py::arg("tolerance")=1e-9);
    m.def("double_staircase",py::overload_cast<const Polygon&,Point,double,double>(&paper::double_staircase),
          py::arg("polygon"),py::arg("source"),
          py::arg("orientation"),py::arg("tolerance")=1e-9);
}
