"""Figure: E3 release-physics coefficient, robustness and secondary responses, 95% site-bootstrap intervals."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from forest import D, forest

e3 = json.loads((D / "e3_results.json").read_text())
rb = json.loads((D / "e3b_results.json").read_text())
row = lambda label, v: (label, v["beta"], *v["ci"])
rows = [("Primary",), row("Wet:dry log ratio, all sites", e3["primary"]),
        ("Robustness",), *[row(f"Without {k}", v) for k, v in rb["regions"].items()],
        row("Dry group by class only", rb["classes"]), row("At least 1,000 reads", rb["depth"]),
        row("Wet index alone", rb["wet"]), row("Dry index alone", rb["dry"]),
        ("Responses",), row("Log wet-discharged share", e3["log_AW_share"]), row("Log dry-released share", e3["log_DD_share"]),
        row("Log richness", e3["log_richness"])]
forest(rows, "Coefficient per unit of the release-physics index", "fig_release",
       f"Release physics predicts airborne fungal composition ({e3['samples']:,} samples, {e3['sites']} sites)")
