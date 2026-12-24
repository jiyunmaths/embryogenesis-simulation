"""Post-score identified intervals for continuous marker superiority from binary classes."""
import hashlib
import json
from pathlib import Path


EXPECTED = "d9b98029dbe0bee10f70d1fa93efc76d7235f602d6298d07fad99a056dfe7e67"


def bounds(preferred_treated, preferred_control):
    # Any preferred-vs-other pair has known order under a common per-marker cut.
    return (preferred_treated * (1 - preferred_control),
            1 - (1 - preferred_treated) * preferred_control)


def main():
    source = Path(__file__).with_name("score.json")
    if hashlib.sha256(source.read_bytes()).hexdigest() != EXPECTED:
        raise ValueError("Source score revision differs")
    groups = json.loads(source.read_text())["groups"]
    result = {}
    for marker in ["NANOG_positive", "GATA6_positive"]:
        arms = {}
        for stage in ["early", "late"]:
            p, q = [groups[stage + arm]["mean_marker_fraction"][marker] for arm in ("_inhib", "_vehicle")]
            if marker == "GATA6_positive":
                p, q = 1 - p, 1 - q
            arms[stage] = bounds(p, q)
        arms["late_minus_early"] = [arms["late"][0] - arms["early"][1], arms["late"][1] - arms["early"][0]]
        result[marker] = arms
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
