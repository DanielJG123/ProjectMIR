#pragma once

#include "projectmir/paper_structures.hpp"
#include <algorithm>
#include <functional>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace projectmir::detail::events {
template<class Point> struct FrontierVertex { Point point; paper::VertexRef ref; bool tip{}; };
template<class Point> struct FrontierEdge { Point a,b; paper::EdgeRef ref; };
template<class Point> struct FrontierNode {
    Point point;
    paper::StaircaseSegmentKind incoming{paper::StaircaseSegmentKind::horizontal};
    std::optional<paper::EdgeRef> boundary_edge;
    std::optional<paper::VertexRef> polygon_vertex;
    bool is_tip{};
};

// Shared exact construction over an ordered field. The nearest left boundary
// on each open vertex-height slab is affine; its running rightmost envelope
// is the anchored-rectangle frontier. Preserve all aligned vertex incidences.
template<class Point>
std::vector<FrontierNode<Point>> staircase_frontier(
    const Point& source,const Point& left,const Point& down,
    const std::vector<FrontierVertex<Point>>& vertices,
    const std::vector<FrontierEdge<Point>>& edges) {
    using Number=decltype(source.x);
    using Kind=paper::StaircaseSegmentKind;
    std::vector<Number> levels{source.y,down.y};
    for (const auto& vertex:vertices)
        if (down.y<vertex.point.y && vertex.point.y<source.y) levels.push_back(vertex.point.y);
    std::sort(levels.begin(),levels.end(),std::greater<Number>());
    levels.erase(std::unique(levels.begin(),levels.end()),levels.end());
    auto x_at=[](const FrontierEdge<Point>& edge,const Number& y) -> Number {
        return (edge.a.x+(y-edge.a.y)*(edge.b.x-edge.a.x)/(edge.b.y-edge.a.y));
    };
    std::vector<FrontierNode<Point>> nodes{{left,Kind::horizontal,std::nullopt,std::nullopt,false}};
    auto append=[&](Point point,Kind kind,std::optional<paper::EdgeRef> edge=std::nullopt) {
        const auto& previous=nodes.back().point;
        if (point.x==previous.x && point.y==previous.y) return;
        if (point.x<previous.x || point.y>previous.y ||
            (kind==Kind::horizontal && point.y!=previous.y) ||
            (kind==Kind::vertical && point.x!=previous.x) ||
            (kind==Kind::oblique && (!edge || point.x==previous.x || point.y==previous.y)))
            throw std::logic_error("invalid exact staircase link");
        nodes.push_back({std::move(point),kind,edge,std::nullopt,false});
    };
    Number maximum=left.x,current=source.y;
    for (std::size_t i=0;i+1<levels.size();++i) {
        const Number high=levels[i],low=levels[i+1],middle=(high+low)/2;
        const FrontierEdge<Point>* nearest=nullptr;
        Number nearest_x{};
        for (const auto& edge:edges) {
            if (edge.a.y==edge.b.y || middle<=std::min(edge.a.y,edge.b.y) ||
                middle>=std::max(edge.a.y,edge.b.y)) continue;
            const Number x=x_at(edge,middle);
            if (x<source.x && (!nearest || x>nearest_x)) { nearest=&edge; nearest_x=x; }
        }
        if (!nearest) continue;
        if (high<current) append({maximum,high},Kind::vertical);
        const Number high_x=x_at(*nearest,high),low_x=x_at(*nearest,low);
        if (high_x>maximum) { append({high_x,high},Kind::horizontal); maximum=high_x; }
        if (low_x<=maximum || low_x<=high_x) append({maximum,low},Kind::vertical);
        else {
            if (high_x<maximum)
                append({maximum,high+(maximum-high_x)*(low-high)/(low_x-high_x)},Kind::vertical);
            append({low_x,low},Kind::oblique,nearest->ref); maximum=low_x;
        }
        current=low;
    }
    if (current>down.y) append({maximum,down.y},Kind::vertical);
    append(down,Kind::horizontal);

    // At events a link can contain several polygon vertices. Dropping those
    // incidences can drop contact sets that exist only at the event angle.
    std::vector<FrontierNode<Point>> split{nodes.front()};
    for (std::size_t i=1;i<nodes.size();++i) {
        const auto& a=nodes[i-1].point; const auto& b=nodes[i].point;
        const Number dx=b.x-a.x,dy=b.y-a.y;
        std::vector<std::pair<Number,Point>> interior;
        for (const auto& vertex:vertices) {
            const auto& p=vertex.point;
            if ((p.x-a.x)*dy!=(p.y-a.y)*dx) continue;
            const Number s=dx!=0 ? Number((p.x-a.x)/dx) : Number((p.y-a.y)/dy);
            if (s>0 && s<1) interior.push_back({s,p});
        }
        std::sort(interior.begin(),interior.end(),[](const auto& a,const auto& b){return a.first<b.first;});
        for (const auto& item:interior)
            split.push_back({item.second,nodes[i].incoming,nodes[i].boundary_edge,std::nullopt,false});
        split.push_back(nodes[i]);
    }
    for (auto& node:split) for (const auto& vertex:vertices)
        if (node.point.x==vertex.point.x && node.point.y==vertex.point.y) {
            node.polygon_vertex=vertex.ref; node.is_tip=vertex.tip; break;
        }
    return split;
}
} // namespace projectmir::detail::events
