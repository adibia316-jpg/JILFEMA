"""Checks of "set it up for me": requests → checked proposals. Run with:  python tests/test_setup.py"""

import json
import os
import sys
import warnings

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import setup as SU  # noqa: E402
from jilfema.common import EXAMPLES  # noqa: E402

warnings.filterwarnings("ignore")

CASES = [  # example data, request, expected analysis, expected settings
    ("Interlaboratory results (groups)", "compare Result_mg_kg between labs", "compare_groups",
     {"ht_y": "Result_mg_kg", "ht_by": "Lab", "ht_test": "One-way ANOVA + pairwise comparisons"}),
    ("Interlaboratory results (groups)", "compare results between methods", "compare_groups", {"ht_by": "Method"}),
    ("Daphnia immobilisation (OECD 202)", "calculate EC50 for immobilisation", "dose_response",
     {"dr_x": "Concentration_mg_L", "dr_r": "Immobile", "dr_n": "Exposed"}),
    ("Daphnia immobilisation (OECD 202)", "find the NOEC with 4 replicates", "noec", {"nc_x": "Concentration_mg_L"}),
    ("Daphnia immobilisation (OECD 202)", "plan how many replicates for a NOEC test", "power",
     {"pw_task": "NOEC test: minimum detectable difference (Dunnett)"}),
    ("Calibration curve (HPLC)", "fit regression of Peak_area on Concentration_ug_L", "regression",
     {"reg_x": "Concentration_ug_L", "reg_y": "Peak_area"}),
    ("Algal growth, repeated measures (mixed model)", "model log_OD over Day with repeated measures per flask",
     "mixed_model", {"mm_y": "log_OD", "mm_group": "Flask", "mm_fixed": ["Day"]}),
    ("Invertebrate counts with sampled area (GLM)", "analyse the Count by Site and Season with a GLM", "glm",
     {"glm_y": "Count", "glm_fixed": ["Site", "Season"], "glm_family": "Poisson (counts)"}),
    ("Microbial community (ASV counts, 3 habitats)", "show diversity between habitats", "diversity",
     {"div_group": "Habitat"}),
    ("Dose-response of several compounds (batch)", "get EC50 for each compound", "dose_response",
     {"dr_group": "Compound", "dr_y": "Inhibition_pct"}),
]


def test_requests_become_the_right_settings():
    for ex, text, action, expect in CASES:
        plan = SU.propose(text, EXAMPLES[ex]())
        assert plan and plan["proposal"]["action"] == action, (text, plan and plan["proposal"])
        for k, v in expect.items():
            assert plan["settings"].get(k) == v, (text, k, plan["settings"].get(k))


def test_ai_proposals_are_checked():
    df = EXAMPLES["Interlaboratory results (groups)"]()

    class FakeLLM:
        def __init__(self, answer):
            self.answer = answer

        def create_chat_completion(self, messages, **kw):
            assert "ACTIONS" in messages[0]["content"] and "Result_mg_kg" in messages[0]["content"]
            return {"choices": [{"message": {"content": json.dumps(self.answer)}}]}
    good = SU.propose("compare the labs", df, FakeLLM({"action": "compare_groups",
                                                       "params": {"value": "Result_mg_kg", "group": "Method"}}))
    assert good["by_ai"] and good["settings"]["ht_by"] == "Method" and not good["problems"]
    bad = SU.propose("compare the labs", df, FakeLLM({"action": "compare_groups",
                                                      "params": {"value": "Mercury", "group": "Lab"}}))
    assert any("no column 'Mercury'" in p for p in bad["problems"]) and bad["settings"]["ht_y"] == "Result_mg_kg"
    nonsense = SU.propose("compare Result_mg_kg between labs", df, FakeLLM({"action": "delete_everything"}))
    assert nonsense["proposal"]["action"] == "compare_groups" and not nonsense["by_ai"]
    _, problems = SU.validate({"action": "glm", "params": {"family": "Banana", "response": "Lab"}}, df)
    assert any("not an option" in p for p in problems) and any("not numeric" in p for p in problems)


def test_questions_are_not_requests():
    assert SU.is_request("compare Result between labs") and SU.is_request("Please calculate the EC50")
    assert not SU.is_request("how do I compare groups?") and not SU.is_request("what is an EC50")


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
