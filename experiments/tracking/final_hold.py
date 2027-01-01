"""Check the extended time8 final hold independently of the main replay suite."""

import csv
from pathlib import Path
import simulate as sim


def legacy_count(end):
    return 2 + max(
        0, (sim.ticks(end) - sim.ticks(12.54) + sim.ticks(5.85) - 1) // sim.ticks(5.85)
    )


if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
with Path("diagnostics/final_hold.csv").open("w", encoding="utf8", newline="") as file:
    w = csv.writer(file, lineterminator="\n")
    w.writerow(["seconds", "profile", "legacy_count", "revised_count", "stage_peak"])
    for count in (2, 3):
        end = 12.55 + (count - 2) * 5.85
        assert legacy_count(end) == count + 1
        assert (
            sim.nframes("time8", end) == count
            and sim.nframes("time8", end + 0.001) == count + 1
        )
        for tag, changes in [
            ("plus", [(0, sim.J)]),
            ("minus", [(0, -sim.J)]),
            ("zero", [(0, 0)]),
            ("flip", [(0, sim.J), (6.3, -sim.J), (12, sim.J)]),
        ]:
            old = sim.simulate("time8", end - 0.01, changes, tag)
            new = sim.simulate("time8", end, changes, tag)
            assert len(new["packets"]) == len(old["packets"]) == count
            assert [p[:3] for p in old["packets"]] == [p[:3] for p in new["packets"]]
            assert [x[:4] for x in old["choices"]] == [x[:4] for x in new["choices"]]
            w.writerow(
                [f"{end:.2f}", tag, legacy_count(end), count, max(new["peaks"][:2])]
            )
            print(
                f"{end:.2f} s {tag} old selector at new horizon {legacy_count(end)} new {count} peak {max(new['peaks'][:2]):.10f}"
            )
