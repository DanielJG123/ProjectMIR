#include "../src/moving_staircase_state.hpp"

#include <cstdlib>
#include <iostream>

using namespace projectmir::detail::events;

namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
template<class F> void rejects(F&& action, const char* message) {
    try { action(); } catch (const std::invalid_argument&) { return; }
    throw std::runtime_error(message);
}
const ChainKey left{{0,0},false}, right{{0,0},true};
Endpoint tip(std::size_t i) { return Endpoint::at_vertex({0,i}); }
StepSpec step(InstanceId id, Endpoint a, Endpoint b) { return {id,a,b,std::nullopt}; }
EventAngle at(long long n) { return EventAngle::at(0,0,AlgebraicRoot::rational(n)); }

std::vector<StepSpec> long_chain(std::size_t count, InstanceId first_id=1) {
    std::vector<StepSpec> result;
    for (std::size_t i=0; i<count; ++i)
        result.push_back(step(first_id+i, i==0 ? Endpoint::left() : tip(i),
                              i+1==count ? Endpoint::down() : tip(i+1)));
    return result;
}

void local_work_and_stable_handles() {
    constexpr std::size_t count=20000;
    MovingStaircaseState state({{left,long_chain(count)}});
    const auto* outside=&state.step(400);
    const auto* neighbor=&state.step(10001);
    auto result=state.apply(at(1), {{left,TransitionKind::split,{10000},
        {step(20001,tip(9999),tip(50000)),step(20002,tip(50000),tip(10000))}}});
    require(result.work.step_lookups==1 && result.work.old_steps_visited==1 &&
            result.work.new_steps_validated==2 && result.work.vertex_lookups==2 &&
            result.work.erased==1 && result.work.inserted==2,
            "split traversed more than its local range");
    require(state.size()==count+1 && &state.step(400)==outside && &state.step(10001)==neighbor,
            "local split invalidated an unaffected handle");
    require(state.successor(9999)==20001 && state.successor(20001)==20002 &&
            state.successor(20002)==10001 && state.predecessor(10001)==20002,
            "split lost maintained adjacency");
    for (std::size_t query=0;query<=count;++query) {
        std::size_t visited=0;
        const auto found=state.first_satisfying(left,[&](const StepSpec& item) {
            // The inserted tip 50000 is geometrically between 9999 and 10000.
            const auto index=item.first.kind==EndpointKind::left_foot ? 0 :
                item.first.vertex.vertex==50000 ? 9999 : item.first.vertex.vertex;
            return index>=query;
        },&visited);
        const std::optional<InstanceId> expected=query==count ? std::nullopt :
            std::optional<InstanceId>(query==9999 ? 20001 : query+1);
        require(found==expected && visited<=32,"AVL query lost order or visited too many steps");
    }
    result=state.apply(at(2),{{left,TransitionKind::merge,{20001,20002},
                             {step(20003,tip(9999),tip(10000))}}});
    require(result.work.old_steps_visited==2 && result.work.new_steps_validated==1 &&
            state.size()==count && !state.live(20001) && !state.live(20002),
            "merge did not retire exactly its two steps");
    rejects([&]{state.apply(at(3),{{left,TransitionKind::compound,{20003},
                                  {step(10000,tip(9999),tip(10000))}}});},
            "retired step generation was reused");
    rejects([&]{state.apply(at(3),{{left,TransitionKind::compound,{10000},
                                  {step(20004,tip(9999),tip(10000))}}});},
            "stale outgoing handle was accepted");
    require(state.next_generation()==20004 && state.position()==at(2),
            "rejected batch advanced generation/time");
    std::size_t visited=0;
    require(state.first_satisfying(left,[](const StepSpec& item) {
        return item.first.kind==EndpointKind::vertex && item.first.vertex.vertex>=9999;
    },&visited)==20003 && visited<=32,"AVL index did not follow the merged range");
}

void atomic_double_chain_and_validation() {
    MovingStaircaseState state({{left,long_chain(4)},{right,long_chain(4,5)}});
    const auto* outside=&state.step(4);
    const ChainRewrite split{left,TransitionKind::split,{2},
                            {step(9,tip(1),tip(20)),step(10,tip(20),tip(2))}};
    const ChainRewrite merge{right,TransitionKind::merge,{6,7},{step(11,tip(1),tip(3))}};
    auto invalid=merge;
    invalid.incoming.front().last=tip(9);
    rejects([&]{state.apply(at(1),{split,invalid});},"invalid second chain partially committed");
    require(state.live(2) && state.live(6) && !state.live(9) && state.size()==8 &&
            state.position()==EventAngle::begin(),"failed batch changed before-state");
    rejects([&]{state.apply(at(1),{split,split});},"overlapping independent edits were accepted");
    auto duplicate=split;
    duplicate.incoming={step(9,tip(1),tip(3)),step(10,tip(3),tip(2))};
    rejects([&]{state.apply(at(1),{duplicate});},"unaffected vertex repeated in local edit");
    state.apply(at(1),{merge,split});
    require(state.size(left)==5 && state.size(right)==3 && &state.step(4)==outside,
            "simultaneous double-chain edit damaged unrelated topology");
    require(state.owner(11).right && !state.owner(9).right,
            "step ownership changed during double-chain update");
    // Adjacent independent rewrites may be supplied in reverse chain order.
    auto oblique=step(12,tip(1),tip(20));
    oblique.oblique=projectmir::paper::EdgeRef{0,7};
    state.apply(at(2),{{left,TransitionKind::compound,{10},{step(13,tip(20),tip(2))}},
                       {left,TransitionKind::oblique,{9},{oblique}}});
    require(state.successor(12)==13 && state.predecessor(13)==12,
            "adjacent local edits depended on input ordering");
    require(state.first_satisfying(left,[](const StepSpec&) { return true; })==state.front(left) &&
            !state.first_satisfying(left,[](const StepSpec&) { return false; }),
            "ordered query mishandled chain endpoints");
    auto repeated=state.step(12);
    repeated.id=14;
    rejects([&]{state.apply(at(3),{{left,TransitionKind::oblique,{12},{repeated}}});},
            "unchanged oblique support accepted as oblique event");
}

EventCertificate cert(CertificateId id, const EventAngle& angle,
                      std::vector<InstanceId> dependencies, CertificateKind kind=CertificateKind::step) {
    return {id,angle,kind,left,std::move(dependencies)};
}

void live_queue_is_bounded_and_exact() {
    MovingStaircaseState state({{left,long_chain(3)}});
    LiveCertificateQueue queue(state);
    for (CertificateId id=1; id<=1000; ++id) {
        queue.schedule(cert(id,at(2),{2}));
        require(queue.size()==1 && queue.statistics().dependency_links==1,
                "rescheduling accumulated stale event records");
    }
    require(queue.statistics().peak_size==1 && !queue.contains(999) && queue.contains(1000),
            "queue did not replace its live slot");
    queue.schedule(cert(1000,at(3),{2})); // Same active handle, new angle.
    require(queue.next_angle()==at(3),"active certificate did not reschedule");
    rejects([&]{queue.schedule(cert(999,at(3),{2}));},"retired certificate ID reused");
    queue.schedule(cert(1001,at(3),{1,2},CertificateKind::visibility));
    require(queue.size()==2 && queue.statistics().dependency_links==3,
            "dependent visibility certificate missing");
    queue.apply(at(1),{{left,TransitionKind::split,{2},
                       {step(4,tip(1),tip(20)),step(5,tip(20),tip(2))}}});
    require(queue.empty() && queue.statistics().dependency_links==0,
            "retirement left dependent certificate records behind");
    rejects([&]{queue.schedule(cert(1002,at(3),{2}));},"stale generation entered queue");
    const auto root=EventAngle::at(0,0,AlgebraicRoot::quadratic(1,0,-2,RootBranch::upper));
    const auto same=EventAngle::at(0,0,AlgebraicRoot::quadratic(7,0,-14,RootBranch::upper));
    queue.schedule(cert(1002,root,{4}));
    queue.schedule(cert(1003,same,{5}));
    require(queue.next_batch()->certificates.size()==2 && queue.size()==2,
            "inspecting exact-time batch consumed its certificates");
    const auto batch=queue.pop_next();
    require(batch && batch->certificates.size()==2 && batch->angle==root && queue.empty(),
            "equal irrational roots were not one exact-time batch");
    // Same-time derived events remain possible until the caller closes a batch.
    queue.schedule(cert(1004,root,{1}));
    require(queue.pop_next()->angle==root,"same-time closure advanced event angle");
    const ExactRational tiny=ExactRational(1)/ExactRational(ExactInteger(1)<<512);
    queue.schedule(cert(1005,at(2),{1}));
    queue.schedule(cert(1006,EventAngle::at(0,0,AlgebraicRoot::rational(2+tiny)),{3}));
    require(queue.pop_next()->certificates.size()==1 && queue.size()==1,
            "distinct nearby exact events were merged");
    require(queue.pop_next()->certificates.size()==1 && !queue.pop_next(),
            "event queue did not drain");
    auto wrong_owner=cert(1007,at(3),{1});
    wrong_owner.owner=right;
    rejects([&]{queue.schedule(wrong_owner);},"unknown certificate owner accepted");
}

void queue_updates_only_affected_dependencies() {
    constexpr std::size_t count=10000;
    MovingStaircaseState state({{left,long_chain(count)}});
    LiveCertificateQueue queue(state);
    for (InstanceId id=1; id<=count; ++id) queue.schedule(cert(id,at(2),{id}));
    const auto visited=queue.statistics().dependency_visits;
    auto invalid=step(count+1,tip(5000),tip(5001));
    rejects([&]{queue.apply(at(1),{{left,TransitionKind::compound,{5000},{invalid}}});},
            "invalid topology accepted by queue wrapper");
    require(queue.size()==count && queue.statistics().dependency_visits==visited,
            "failed topology transaction mutated event queue");
    queue.apply(at(1),{{left,TransitionKind::compound,{5000},
                       {step(count+1,tip(4999),tip(5000))}}});
    require(queue.size()==count-1 && queue.statistics().dependency_visits==visited+1 &&
            queue.contains(4999) && queue.contains(5001),
            "local retirement scanned or invalidated unrelated event slots");
    queue.schedule(cert(count+1,at(2),{count+1}));
    require(queue.size()==count && queue.statistics().peak_size==count,
            "new generation enlarged queue beyond live-step count");
    rejects([&]{queue.apply(at(3),{});},"topology update skipped pending event");
    require(queue.size()==count && state.position()==at(1),
            "skipped-event rejection mutated maintained state");
}
} // namespace

int main() {
    try {
        local_work_and_stable_handles();
        atomic_double_chain_and_validation();
        live_queue_is_bounded_and_exact();
        queue_updates_only_affected_dependencies();
        std::cout << "moving staircase state tests passed\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return EXIT_FAILURE;
    }
}
