// Experimental trace of the private, bounded autonomous sweep integration.
// This example maintains staircase topology; it does not compute a MIR.
#include "../src/autonomous_staircase_sweep.hpp"

#include <algorithm>
#include <iostream>
#include <string>
#include <type_traits>

namespace {
using namespace projectmir::detail::events;

void print_angle(const EventAngle& angle) {
    std::cout << "lap=" << angle.lap() << ", quadrant=" << angle.quadrant() << ", t=";
    const auto& root = angle.coordinate();
    if (root.is_rational()) {
        std::cout << root.rational_value();
    } else if (root.is_polynomial()) {
        const auto p=root.polynomial();
        const auto bounds=root.bounds();
        std::cout << "root in (" << bounds.first << ',' << bounds.second << ") of [";
        for (std::size_t i=0;i<p.size();++i)
            std::cout << (i ? " + " : "") << '(' << p[i] << ")*t^" << i;
        std::cout << " = 0]";
    } else {
        std::cout << (root.branch() == RootBranch::lower ? "lower" : "upper")
                  << " root of [t^2 + (" << root.quadratic_linear()
                  << ")*t + (" << root.quadratic_constant() << ") = 0]";
    }
}

void print_chain(const ChainKey& chain) {
    std::cout << (chain.right ? "lower-right" : "lower-left")
              << " source(" << chain.source.ring << ':' << chain.source.vertex << ')';
}

void print_endpoint(const Endpoint& endpoint) {
    switch (endpoint.kind) {
        case EndpointKind::left_foot: std::cout << "left-foot"; break;
        case EndpointKind::down_foot: std::cout << "down-foot"; break;
        case EndpointKind::vertex:
            std::cout << "vertex(" << endpoint.vertex.ring << ':' << endpoint.vertex.vertex << ')';
            break;
    }
}

void print_step(const StepSpec& step) {
    std::cout << "step#" << step.id << ' ';
    print_endpoint(step.first);
    std::cout << " -> ";
    print_endpoint(step.last);
    std::cout << "; oblique=";
    if (step.oblique)
        std::cout << "edge(" << step.oblique->ring << ':' << step.oblique->edge << ')';
    else
        std::cout << "none (axis-aligned links)";
    std::cout << '\n';
}

void print_event(const SweepEvent& event) {
    std::visit([](const auto& item) {
        using T = std::decay_t<decltype(item)>;
        std::cout << "  event: ";
        print_chain(item.chain);
        std::cout << " / ";
        if constexpr (std::is_same_v<T,InteriorStepEvent>) {
            switch (item.kind) {
                case InteriorEventKind::merge: std::cout << "interior merge"; break;
                case InteriorEventKind::split: std::cout << "interior split"; break;
                case InteriorEventKind::oblique_appears: std::cout << "interior oblique appears"; break;
                case InteriorEventKind::oblique_disappears: std::cout << "interior oblique disappears"; break;
            }
        } else if constexpr (std::is_same_v<T,EndpointStepEvent>) {
            switch (item.kind) {
                case EndpointEventKind::left_oblique_disappears: std::cout << "left-foot oblique disappears"; break;
                case EndpointEventKind::down_oblique_appears: std::cout << "down-foot oblique appears"; break;
                case EndpointEventKind::left_oblique_appears: std::cout << "left-foot oblique appears"; break;
                case EndpointEventKind::down_oblique_disappears: std::cout << "down-foot oblique disappears"; break;
            }
            const auto edge=item.oblique_edge.value_or(item.foot_edge);
            std::cout << " on edge(" << edge.ring << ':' << edge.edge << ") with foot on edge("
                      << item.foot_edge.ring << ':' << item.foot_edge.edge << ')';
        } else if constexpr (std::is_same_v<T,EndpointVertexEvent>) {
            std::cout << (item.foot == RayFootKind::left ? "left-foot vertex " : "down-foot vertex ")
                      << (item.kind == EndpointVertexKind::entry ? "entry" : "loss")
                      << " at vertex(" << item.vertex.ring << ':' << item.vertex.vertex << ')';
        } else if constexpr (std::is_same_v<T,EndpointSplitEvent>) {
            std::cout << "first-step horizontal split at vertex(" << item.vertex.ring << ':' << item.vertex.vertex << ')';
        } else if constexpr (std::is_same_v<T,DownRayShiftEvent>) {
            std::cout << "down-ray shift at vertex(" << item.vertex.ring << ':' << item.vertex.vertex << ')';
        } else if constexpr (std::is_same_v<T,LeftRayShiftEvent>) {
            std::cout << "left-ray shift at vertex(" << item.vertex.ring << ':' << item.vertex.vertex << ')';
        } else if constexpr (std::is_same_v<T,SweepContact>) {
            std::cout << "contact only: " << item.reason;
            if (item.vertex) std::cout << " vertex(" << item.vertex->ring << ':' << item.vertex->vertex << ')';
            if (item.edge) std::cout << " edge(" << item.edge->ring << ':' << item.edge->edge << ')';
            if (item.foot) std::cout << (*item.foot==RayFootKind::left ? " left-foot" : " down-foot");
        } else if constexpr (std::is_same_v<T,StepVertexContactEvent>) {
            std::cout << "compound contact at vertex(" << item.vertex.ring << ':' << item.vertex.vertex << ')';
        } else if constexpr (std::is_same_v<T,TwoFootStepEvent>) {
            std::cout << "two-foot ";
            if (item.kind==TwoFootEventKind::vertex_entry)
                std::cout << "vertex entry at vertex(" << item.vertex->ring << ':' << item.vertex->vertex << ')';
            else std::cout << (item.kind==TwoFootEventKind::oblique_appears ? "oblique appears" : "oblique disappears")
                           << " on edge(" << item.oblique->ring << ':' << item.oblique->edge << ')';
        }
        std::cout << '\n';
    },event);
}

void print_trace(const AutonomousSweepTrace& trace, std::size_t batch) {
    std::cout << "\nBatch " << batch << ": ";
    print_angle(trace.angle);
    std::cout << '\n';
    for (const auto& event : trace.events) print_event(event);
    for (const auto& pair:trace.alignments)
        std::cout << "  double-staircase alignment: vertex(" << pair.first.ring << ':' << pair.first.vertex
                  << ") / vertex(" << pair.second.ring << ':' << pair.second.vertex << ")\n";
    for (const auto& ray:trace.rays) {
        std::cout << "  closed ray: "; print_chain(ray.chain);
        std::cout << (ray.foot==RayFootKind::left ? " / left" : " / down")
                  << "; world foot=(" << ray.geometry.at.point.x << ',' << ray.geometry.at.point.y << "); vertices=";
        for (const auto v:ray.geometry.vertices) std::cout << '(' << v.ring << ':' << v.vertex << ')';
        std::cout << '\n';
    }
    for (const auto& patch:trace.closed) {
        std::cout << "  exact-event frontier: "; print_chain(patch.chain);
        std::cout << "; affected steps=" << patch.before_steps.size() << "; contacts=";
        for (const auto& node:patch.nodes) if (node.polygon_vertex)
            std::cout << '(' << node.polygon_vertex->ring << ':' << node.polygon_vertex->vertex << ')';
        std::cout << '\n';
    }
    if (trace.rewrites.empty()) std::cout << "  topology unchanged\n";
    for (const auto& rewrite : trace.rewrites) {
        std::cout << "  rewrite: ";
        print_chain(rewrite.chain);
        std::cout << '\n';
        for (const auto id : rewrite.outgoing) {
            const auto old = std::find_if(trace.retired.begin(),trace.retired.end(),
                [id](const StepSpec& step) { return step.id == id; });
            if (old == trace.retired.end()) throw std::logic_error("trace lacks retired step");
            std::cout << "    retired ";
            print_step(*old);
        }
        for (const auto& step : rewrite.incoming) {
            std::cout << "    created ";
            print_step(step);
        }
    }
}

void print_work(const AutonomousStaircaseSweep& sweep) {
    const auto& work = sweep.work();
    std::cout << "Work: initial_frontier_builds=" << work.initial_frontier_builds
              << ", discoveries=" << work.discoveries << ", batches=" << work.batches
              << ", retired_steps=" << work.retired_steps
              << ", created_steps=" << work.created_steps
              << ", compound_patches=" << work.compound_patches
              << ", compound_old_steps=" << work.compound_old_steps
              << ", compound_edges=" << work.compound_edges
              << ", ray_patch_queries=" << work.ray_patch_queries
              << ", step_patch_queries=" << work.step_patch_queries
              << ", step_patch_edges_tested=" << work.step_patch_edges_tested
              << ", range_expanded_steps=" << work.range_expanded_steps
              << ", range_closure_edge_tests=" << work.range_closure_edge_tests
              << ", completeness_checks=" << work.completeness_checks
              << ", completeness_repairs=" << work.completeness_repairs
              << ", ray_patch_edges_tested=" << work.ray_patch_edges_tested
              << ", ray_validation_edges_tested=" << work.ray_validation_edges_tested
              << ", closed_patches=" << work.closed_patches
              << ", closed_patch_edge_tests=" << work.closed_patch_edge_tests
              << ", boundary_frontier_builds=" << work.boundary_frontier_builds
              << ", double_staircase_pairs=" << work.double_staircase_pairs
              << ", visibility_regions=" << work.visibility_regions
              << ", fixed_step_indices=" << work.fixed_step_indices
              << ", fixed_step_moments_tested=" << work.fixed_step_moments_tested << '\n';
}
} // namespace

int main(int argc, char** argv) {
    const bool extended = argc == 2 && (std::string(argv[1]) == "--extended" ||
                                      std::string(argv[1]) == "--until-unsupported");
    const bool alignment = argc == 2 && std::string(argv[1]) == "--alignment";
    const bool full_turn = argc == 2 && std::string(argv[1]) == "--full-turn";
    if (argc != 1 && !extended && !alignment && !full_turn) {
        std::cerr << "Usage: " << argv[0] << " [--extended|--alignment|--full-turn]\n";
        return 2;
    }

    try {
        // This fixture is already canonical (CCW, hole-free); source indices
        // refer to the listed vertices and remain visible in the trace.
        projectmir::Polygon polygon{
            {{-10,-10},{0,3},{3,-10},{5,1},{7.75,-10},{12,14},{8,8},{2,12},{-2,4}}, {}};
        if (alignment) polygon.outer={{-10,-10},{0,3},{3,-10},{16,-11},{10,3},{16,14},{8,8},{2,12},{-4,4}};
        if (full_turn) {
            std::cout << std::unitbuf << "Full rotation: both chains in every source-active interval\n";
            const auto from=EventAngle::at(0,0,AlgebraicRoot::rational(0));
            std::size_t sources=0,intervals=0,batches=0,repairs=0;
            for (std::size_t i=0;i<polygon.outer.size();++i) {
                const projectmir::paper::VertexRef u{0,i};
                const auto active=source_active_intervals(polygon,u,from,from.shifted_quarters(4));
                if (active.empty()) continue;
                ++sources;
                for (const auto& interval:active) {
                    std::cout << "source=" << i << "; begin "; print_angle(interval.begin);
                    std::cout << "; end "; print_angle(interval.end); std::cout << '\n';
                    AutonomousStaircaseSweep sweep(polygon,u,interval.begin,interval.end,{true,interval.ends_at_deactivation});
                    while (sweep.advance()) {
                        for (const auto& event:sweep.trace().back().events)
                            if (const auto* contact=std::get_if<SweepContact>(&event);contact && contact->repair) ++repairs;
                    }
                    if (!sweep.finished()) throw std::logic_error("full-turn source interval did not finish");
                    ++intervals; batches+=sweep.work().batches;
                    print_work(sweep);
                }
            }
            std::cout << "Completed full rotation: " << sources << " reflex sources, " << intervals
                      << " active intervals, " << batches << " batches, " << repairs << " committed repair witnesses.\n";
            return 0;
        }
        const projectmir::paper::VertexRef source{0,6};
        const auto begin = EventAngle::at(-1,3,AlgebraicRoot::rational(1000));
        const auto end = EventAngle::at(0,0,AlgebraicRoot::rational(
            alignment ? ExactRational(1)/1000 : extended ? ExactRational(1) : ExactRational(3)/10));
        AutonomousStaircaseSweep sweep(polygon,source,begin,end);

        std::cout << std::unitbuf
                  << "Experimental moving-staircase trace (no rectangle search)\n"
                  << "theta = 2*pi*lap + quadrant*pi/2 + atan(t)\nBegin: ";
        print_angle(begin);
        std::cout << "\nEnd:   ";
        print_angle(end);
        std::cout << "\nInitial chains (vertex/edge references are ring:index):\n";
        for (bool right : {false,true}) {
            const ChainKey chain{source,right};
            std::cout << "  ";
            print_chain(chain);
            std::cout << '\n';
            for (std::optional<InstanceId> id = sweep.state().front(chain); id;
                 id = sweep.state().successor(*id)) {
                std::cout << "    ";
                print_step(sweep.state().step(*id));
            }
        }

        auto print_f=[&] {
            if (!alignment) return;
            std::cout << "  f(vertex 1): ";
            if (const auto relation=sweep.f({0,1})) { print_endpoint(relation->upper); std::cout << " on step#" << relation->step; }
            else std::cout << "none";
            std::cout << '\n';
        };
        print_f();
        try {
            while (sweep.advance()) { print_trace(sweep.trace().back(),sweep.work().batches); print_f(); }
        } catch (const UnresolvedStepEvent& error) {
            std::cout << "\nStopped before unsupported event: " << error.what() << "\nPending key: ";
            if (const auto pending = sweep.next_angle()) print_angle(*pending);
            else std::cout << "none";
            std::cout << "\nThe pending event was not committed.\n";
            print_work(sweep);
            return 1;
        }
        std::cout << "\nCompleted requested interval.\n";
        print_work(sweep);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Trace could not start: " << error.what() << '\n';
        return 1;
    }
}
