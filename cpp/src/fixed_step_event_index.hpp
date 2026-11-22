#pragma once

#include "common_visibility.hpp"
#include <map>

namespace projectmir::detail::events {

enum class FixedStepIncidence { merge, split, hinge, axis };
struct FixedStepWitness {
    FixedStepIncidence kind;
    std::optional<paper::VertexRef> vertex;
    std::optional<paper::EdgeRef> edge;
};
struct FixedStepMoment {
    EventAngle angle;
    std::vector<FixedStepWitness> witnesses;
};

// The fixed-(a,b) projection of the Section 4.2 event map. Built once per
// ordered pair, reused across step generations and both source chains. The
// common-visibility boundary is continuous; this list records only the finite
// angles needed by the moving step. Source-rectangle and live-support guards
// still belong to the sweep, not to this source-independent map.
class FixedStepEventIndex {
public:
    FixedStepEventIndex(const Polygon& polygon,const ExactVisibilityRegion& a,const ExactVisibilityRegion& b)
        : common_(a,b) {
        std::map<EventAngle,std::vector<FixedStepWitness>> moments;
        auto roots=[&](auto equation,const FixedStepWitness& witness,auto guard) {
            for (unsigned q=0;q<4;++q) {
                ++equations_;
                const auto candidates=nonnegative_roots(equation(q));
                if (candidates.persistent_equality)
                    throw std::logic_error("distinct fixed endpoints produced a persistent step equation");
                for (const auto& root:candidates.isolated) {
                    ++roots_;
                    const auto angle=EventAngle::at(0,q,root);
                    if (guard(angle)) moments[angle].push_back(witness);
                }
            }
        };
        const auto pa=a.origin(),pb=b.origin();
        roots([&](unsigned q) { return vertex_alignment_equation(pa,pb,q,false); },
            {FixedStepIncidence::merge,{},{}},[](const EventAngle&) { return true; });
        for (std::size_t r=0;r<=polygon.holes.size();++r) {
            const auto& ring=interior_detail::ring(polygon,r);
            for (std::size_t i=0;i<ring.size();++i) {
                const paper::VertexRef v{r,i};
                const auto p=event_geometry::exact(ring[i]);
                if (!(v==a.source()) && !(v==b.source()) && common_.contains(p))
                    roots([&](unsigned q) { return vertex_alignment_equation(p,pb,q,true); },
                        {FixedStepIncidence::split,v,{}},[](const EventAngle&) { return true; });
                const auto e=event_geometry::exact(ring[(i+1)%ring.size()]);
                const paper::EdgeRef edge{r,i};
                roots([&](unsigned q) { return hinge_edge_equation(pa,pb,p,e,q); },
                    {FixedStepIncidence::hinge,{},edge},[&](const EventAngle& angle) {
                        const auto t=QuadraticValue::generator(angle.coordinate());
                        const auto aq=quarter_coordinates(pa,angle.quadrant()),bq=quarter_coordinates(pb,angle.quadrant());
                        const auto hx=QuadraticValue(aq.x)+t*QuadraticValue(aq.y);
                        const auto hy=QuadraticValue(bq.y)-t*QuadraticValue(bq.x);
                        const auto norm=QuadraticValue(1)+t*t;
                        const auto x=(hx-t*hy)/norm,y=(t*hx+hy)/norm;
                        AlgebraicPoint h;
                        switch (angle.quadrant()) {
                            case 0: h={x,y}; break;
                            case 1: h={-y,x}; break;
                            case 2: h={-x,-y}; break;
                            default: h={y,-x}; break;
                        }
                        // Supporting-line intersection alone is insufficient.
                        if (!(QuadraticValue(std::min(p.x,e.x))<=h.x && h.x<=QuadraticValue(std::max(p.x,e.x)) &&
                              QuadraticValue(std::min(p.y,e.y))<=h.y && h.y<=QuadraticValue(std::max(p.y,e.y)))) return false;
                        return common_.contains(h);
                    });
                // Axis collapse may touch an endpoint of an oblique portion,
                // rather than the hinge. Keep these cheap linear possibilities;
                // the live step decides whether this edge is an actual support.
                for (bool horizontal:{false,true})
                    roots([&](unsigned q) { return vertex_alignment_equation(p,e,q,horizontal); },
                        {FixedStepIncidence::axis,{},edge},[](const EventAngle&) { return true; });
            }
        }
        for (auto& moment:moments) moments_.push_back({moment.first,std::move(moment.second)});
    }
    const ExactCommonVisibility& common() const { return common_; }
    const std::vector<FixedStepMoment>& moments() const { return moments_; }
    std::size_t equations() const { return equations_; }
    std::size_t roots() const { return roots_; }
    // Binary search at the current local orientation; the caller wraps once
    // and stops as soon as a moment passes its live-step admissibility guards.
    std::size_t lower_bound(const EventAngle& angle,bool inclusive) const {
        const auto key=EventAngle::at(0,angle.quadrant(),angle.coordinate());
        auto it=std::lower_bound(moments_.begin(),moments_.end(),key,
            [](const FixedStepMoment& moment,const EventAngle& key) { return moment.angle<key; });
        if (!inclusive && it!=moments_.end() && it->angle==key) ++it;
        return static_cast<std::size_t>(it-moments_.begin());
    }
private:
    ExactCommonVisibility common_;
    std::vector<FixedStepMoment> moments_;
    std::size_t equations_{},roots_{};
};

} // namespace projectmir::detail::events
