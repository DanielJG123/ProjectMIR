"""Generate certify_copy.inc: certify_paper_family with per-step timers (for f_detail.cpp).

Usage: python make_certify_copy.py cpp/src/exact_paper_family.hpp [--substeps] > certify_copy.inc
--substeps also times the steps inside the per-angle evaluation loop (j1..j5);
note that j2 is inclusive of j3..j5.
The copy is renamed timed_certify; the library is not modified.
"""
import re
import sys

text = open(sys.argv[1], encoding="utf-8").read()
start = text.index("inline std::vector<PaperCandidate> certify_paper_family(")
end = text.index("\n}\n", start) + 3
body = text[start:end].replace("certify_paper_family(", "timed_certify(", 1)
SUBS = [
    ("const auto cells=support_cells(polygon,family.contacts,quadrant);",
     'std::vector<b2_detail::ChartWindow> cells; {TT t("a support cells"); cells=support_cells(polygon,family.contacts,quadrant);}'),
    ("auto solution=solve(equations);",
     'Solution<EventGerm> solution; {TT t("b solve base system"); solution=solve(equations);}'),
    ("for (const auto& pivot:solution.rank_certificates) {",
     '{TT t("c rank-certificate roots"); for (const auto& pivot:solution.rank_certificates) {'),
    ("            if (!solution.consistent) {",
     '            }\n            if (!solution.consistent) {TT t("d inconsistent residual roots");'),
    ("if (!restrictions) restrictions=incidence_rows(polygon,quadrant);",
     'if (!restrictions) {TT t("e incidence rows"); restrictions=incidence_rows(polygon,quadrant);}'),
    ("const auto next=solve(restricted);",
     'Solution<EventGerm> next; {TT t("f solve restricted (exceptional)"); next=solve(restricted);}'),
    ("if (family_branch_below_incumbent(polygon,family.contacts,z,quadrant,cells)) {",
     'bool below; {TT t("g incumbent bound"); below=family_branch_below_incumbent(polygon,family.contacts,z,quadrant,cells);} '
     '++NB[below?"bound pruned":"bound not pruned"]; if (below) {'),
    ("rectangle_curve_critical_angles(polygon,z,quadrant,begin,end,stationary,boundary,",
     '{TT t("h critical angles (stationary+incidence roots)"); rectangle_curve_critical_angles(polygon,z,quadrant,begin,end,stationary,boundary,'),
    ("exceptional ? all_incidences : figure2_features);", "exceptional ? all_incidences : figure2_features);}"),
    ("if ((!full_boundary_scan || figure2) && !exceptional) {",
     'if ((!full_boundary_scan || figure2) && !exceptional) {TT t("i endpoint BC roots");'),
    ("auto angles=stationary;",
     'TT tj("j evaluate angles + containment"); NB["angles evaluated"]+=stationary.size()+boundary.size()+2; auto angles=stationary;'),
    ("auto candidates=paper_family_at_event(polygon,family,angle);",
     'std::vector<PaperCandidate> candidates; {TT t("k singular events"); candidates=paper_family_at_event(polygon,family,angle);}'),
]
if "--substeps" in sys.argv:
    SUBS += [
        ("if (angle.quadrant()!=quadrant || !corner_supports_admit(polygon,family.contacts,angle)) continue;",
         'if (angle.quadrant()!=quadrant) continue; {bool ok; {TT t("j1 corner_supports_admit"); ok=corner_supports_admit(polygon,family.contacts,angle);} if (!ok) continue;}'),
        ("bool pole=false;", 'bool pole=false; TT tv("j2 evaluate z(theta)");'),
        ("if (!(values[0]<values[1] && values[2]<values[3])) continue;",
         'if (!(values[0]<values[1] && values[2]<values[3])) {++NB["j2 nonpositive"];continue;}'),
        ("if (!realizes(polygon,family.contacts,r) || !candidate_contained(polygon,r)) continue;",
         '{bool ok; {TT t("j3 realizes"); ok=realizes(polygon,family.contacts,r);} if (!ok) {++NB["j3 not realized"];continue;}} '
         '{bool below; {TT t("j4 area vs incumbent"); below=area_below_incumbent(r.area());} if (below) {++NB["j4 below incumbent"];continue;}} '
         '{bool ok; {TT t("j5 exact containment"); ok=candidate_contained(polygon,r);} if (!ok) {++NB["j5 not contained"];continue;}}'),
    ]
for old, new in SUBS:
    if old not in body:
        sys.exit(f"pattern not found (source changed?): {old}")
    body = body.replace(old, new, 1)
sys.stdout.write(body)
