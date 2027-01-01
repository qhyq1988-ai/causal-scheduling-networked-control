"""Regenerate the finite experiments. Every run starts in a new directory."""

import argparse
import hashlib
import importlib.metadata
import json
import math
import os
import platform
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REF = ROOT / "reference"
EXP = ROOT / "experiments"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_inputs():
    manifest = json.loads((ROOT / "checksums.json").read_text("utf8"))
    for name, value in manifest.items():
        assert digest(ROOT / name) == value, (
            f"Unexpected input or reference bytes: {name}"
        )
    return len(manifest)


def compare(a, b, path):
    if type(a) is not type(b):
        raise AssertionError(f"Type mismatch at {path}: {type(a)} vs {type(b)}")
    if isinstance(a, dict):
        assert a.keys() == b.keys(), path
        for k in a:
            compare(a[k], b[k], path + "/" + k)
    elif isinstance(a, list):
        assert len(a) == len(b), path
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, f"{path}/{i}")
    elif isinstance(a, float):
        assert math.isfinite(a) and math.isclose(a, b, abs_tol=1e-9, rel_tol=0), (
            path,
            a,
            b,
        )
    else:
        assert a == b, (path, a, b)


def normalize(name, obj):
    # Runtime on one machine carries no scientific meaning.
    if name == "wire_audit":
        obj.pop("decision_ns")
    if name == "replays":
        for row in obj:
            for c in row["choices"]:
                assert len(c) == 5
                c.pop()
    return obj


def main():
    if not __debug__:
        raise SystemExit("Run without -O. The certificates require assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--out", type=Path, help="New directory. Existing paths are refused."
    )
    p.add_argument(
        "--check-inputs",
        action="store_true",
        help="Check bundled files only. No simulation.",
    )
    args = p.parse_args()
    print("Checked input and reference files", check_inputs(), flush=True)
    if args.check_inputs:
        return
    if args.out:
        out = args.out.resolve()
        out.mkdir(parents=True, exist_ok=False)
    else:
        (ROOT / "build").mkdir(exist_ok=True)
        out = Path(tempfile.mkdtemp(prefix="run-", dir=ROOT / "build"))
    print("Output", out, flush=True)
    for folder in ["logs", "results", "evidence", "diagnostics"]:
        (out / folder).mkdir()
    csv = "evidence/public_eta_50ms.csv"
    (out / csv).write_bytes((ROOT / csv).read_bytes())
    env = {
        **os.environ,
        "PYTHONUTF8": "1",
        "PYTHONDONTWRITEBYTECODE": "1",
        "PYTHONHASHSEED": "0",
    }

    def launch(group, script):
        print("Running", group, script, flush=True)
        source = EXP / group / (script + ".py") if group else ROOT / (script + ".py")
        logfile = out / "logs" / (script + ".log")
        with logfile.open("wb") as log:
            status = subprocess.run(
                [sys.executable, "-B", "-u", str(source)],
                cwd=out,
                stdout=log,
                stderr=subprocess.STDOUT,
                env=env,
            )
        if status.returncode:
            print(logfile.read_text("utf8", errors="replace")[-2500:], file=sys.stderr)
            raise SystemExit(f"Failed: {script}. See {logfile}")

    for name in [
        "tree",
        "physics",
        "batch",
        "independent_batch",
        "rolling",
        "irregular",
    ]:
        launch("tracking", name)
    launch("networks", "check_contacts")
    launch("networks", "check_rolling")
    for name in ["discrete", "periods", "actuator", "fixed_delay", "endpoints"]:
        launch("certificates", name)
    for name in [
        "certify",
        "joint",
        "simulate",
        "audit_replay",
        "ablation",
        "final_hold",
    ]:
        launch("tracking", name)
    files = sorted((out / "results").glob("*.json"))
    assert {p.name for p in files} == {
        p.name for p in (REF / "tracking").glob("*.json")
    }
    for file in files:
        value = normalize(file.stem, json.loads(file.read_text("utf8")))
        compare(
            value,
            json.loads((REF / "tracking" / file.name).read_text("utf8")),
            file.name,
        )
    launch("", "tables")
    launch("", "figures")
    for file in sorted((REF / "tables").glob("*.csv")):
        assert file.read_bytes() == (out / "tables" / file.name).read_bytes(), file.name
    assert {p.name for p in (out / "tables").glob("*.csv")} == {
        p.name for p in (REF / "tables").glob("*.csv")
    }
    assert len(list((out / "figures").glob("*.pdf"))) == 6
    assert len(list((out / "figures").glob("*.svg"))) == 6
    git = (
        subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=ROOT,
            text=True,
            capture_output=True,
            check=False,
        )
        if (ROOT / ".git").exists()
        else None
    )
    report = dict(
        status="PASS",
        groups=["E1", "E2", "E3", "E4", "E5", "E6"],
        python=platform.python_version(),
        dependencies={
            k: importlib.metadata.version(k)
            for k in ["numpy", "reportlab", "pillow", "charset-normalizer"]
        },
        commit=git.stdout.strip() if git and not git.returncode else None,
        tracking_files=len(files),
        fresh_extended_replays=314,
        paired_ablations=17,
        final_hold_pairs=8,
        exact_contact_budgets=49152,
        state_horizon_entries=1973655,
        manifest_sha256=digest(ROOT / "checksums.json"),
        output_sha256={
            k.relative_to(out).as_posix(): digest(k)
            for k in sorted(out.rglob("*"))
            if k.is_file()
        },
    )
    (out / "run.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf8", newline="\n"
    )
    print("PASS E1-E6. See", out / "run.json")


if __name__ == "__main__":
    main()
