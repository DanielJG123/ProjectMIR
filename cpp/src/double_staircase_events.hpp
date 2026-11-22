#pragma once

// Section 4.3: horizontal alignments between vertices of V(u). These are
// distinct from changes to either single staircase. Reuse the complete
// closed source-ray stream to obtain the visible polygon vertices, including
// vertices visible only along a tangent ray.
#include "source_ray_events.hpp"
#include <set>

namespace projectmir::detail::events {

struct DoubleStaircasePair { paper::VertexRef first,second; };
struct DoubleStaircaseMoment {
    EventAngle angle;
    std::vector<DoubleStaircasePair> pairs;
};

class DoubleStaircaseEventIndex {
public:
    DoubleStaircaseEventIndex(const Polygon& polygon,const SourceRayIndex& visibility) {
        std::set<std::pair<std::size_t,std::size_t>> visible;
        for (const auto& moment:visibility.moments()) for (const auto v:moment.vertices)
            visible.emplace(v.ring,v.vertex);
        std::vector<paper::VertexRef> vertices;
        for (const auto& v:visible) {
            const paper::VertexRef ref{v.first,v.second};
            vertices.push_back(ref);
            const auto& ring=interior_detail::ring(polygon,ref.ring);
            const auto a=event_geometry::exact(ring[(ref.vertex+ring.size()-1)%ring.size()]);
            const auto b=event_geometry::exact(ring[ref.vertex]),c=event_geometry::exact(ring[(ref.vertex+1)%ring.size()]);
            if (event_geometry::cross(event_geometry::difference(b,a),event_geometry::difference(c,b))<0)
                tips_.insert(v);
        }
        std::map<EventAngle,std::vector<DoubleStaircasePair>> moments;
        for (std::size_t i=0;i<vertices.size();++i) for (std::size_t j=0;j<i;++j) {
            const auto a=event_geometry::exact(interior_detail::vertex(polygon,vertices[j]));
            const auto b=event_geometry::exact(interior_detail::vertex(polygon,vertices[i]));
            for (unsigned q=0;q<4;++q) {
                const auto roots=nonnegative_roots(vertex_alignment_equation(a,b,q,true));
                if (roots.persistent_equality) throw std::invalid_argument("coincident double-staircase vertices");
                for (const auto& root:roots.isolated)
                    moments[EventAngle::at(0,q,root)].push_back({vertices[j],vertices[i]});
            }
        }
        for (auto& moment:moments) moments_.push_back({moment.first,std::move(moment.second)});
    }

    const std::vector<DoubleStaircaseMoment>& moments() const { return moments_; }
    bool is_tip(paper::VertexRef v) const { return tips_.count({v.ring,v.vertex})!=0; }

    std::optional<DoubleStaircaseMoment> next_after(const EventAngle& after) const {
        if (moments_.empty()) return std::nullopt;
        const auto key=EventAngle::at(0,after.quadrant(),after.coordinate());
        auto found=std::upper_bound(moments_.begin(),moments_.end(),key,
            [](const auto& value,const auto& moment) { return value<moment.angle; });
        auto lap=after.lap();
        if (found==moments_.end()) {
            if (lap==std::numeric_limits<std::int64_t>::max()) throw std::overflow_error("double-staircase event lap overflow");
            ++lap; found=moments_.begin();
        }
        return DoubleStaircaseMoment{EventAngle::at(lap,found->angle.quadrant(),found->angle.coordinate()),found->pairs};
    }

private:
    std::vector<DoubleStaircaseMoment> moments_;
    std::set<std::pair<std::size_t,std::size_t>> tips_;
};

} // namespace projectmir::detail::events
