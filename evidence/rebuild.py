"""Documented timestamp syntax repair, original source unchanged; preserve strictISOv1."""

import argparse
import bisect
import csv
import hashlib
import io
import json
import zipfile
from datetime import datetime
from fractions import Fraction as F
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(
    description="Rebuild the floating-input profile from the original UCI archive."
)
parser.add_argument("zipfile", type=Path)
parser.add_argument("--out", type=Path, default=HERE.parent / "build" / "source-data")
args = parser.parse_args()
if not __debug__:
    raise RuntimeError("Run without -O")
OUT = args.out


def seconds(delta):
    return F(delta.days * 86400 + delta.seconds) + F(delta.microseconds, 10**6)


def main():
    raw = args.zipfile
    assert (
        hashlib.sha256(raw.read_bytes()).hexdigest()
        == "233334eeb5370e594ea621796ca2d693bd4980cc2bb24fa749b1b633a4993c8d"
    ), "Expected the original UCI archive"
    with zipfile.ZipFile(raw) as z:
        wb = openpyxl.load_workbook(
            io.BytesIO(z.read("dataset_02052023.xlsx")), read_only=True, data_only=True
        )
    rows = wb["data"].iter_rows(values_only=True)
    headers = next(rows)
    iv = headers.index("Speed_J0")
    it = headers.index("Timestamp")
    runs = []
    run = []
    repaired = []
    invalid = []
    total = 0
    for number, row in enumerate(rows, 2):
        total += 1
        text = str(row[it])
        original = text
        if len(text) >= 2 and text[0] == '"' and text[-1] == '"':
            text = json.loads(text)
            assert isinstance(text, str)
            repaired.append(number)
        try:
            v = F(str(row[iv]))
            stamp = datetime.fromisoformat(text.replace("Z", "+00:00"))
        except (TypeError, ValueError, ZeroDivisionError):
            invalid.append(number)
            if run:
                runs.append(run)
            run = []
            continue
        if run and not 0 < seconds(stamp - run[-1][1]) <= 2:
            runs.append(run)
            run = []
        run.append((number, stamp, v, original))
    if run:
        runs.append(run)
    winner = max(runs, key=lambda a: (seconds(a[-1][1] - a[0][1]), -a[0][0]))
    origin = winner[0][1]
    converted = [
        (number, seconds(stamp - origin), v, original, stamp.isoformat())
        for number, stamp, v, original in winner
    ]
    assert converted[-1][1] >= 100
    stop = next(i for i, row in enumerate(converted) if row[1] >= 100)
    window = converted[: stop + 1]
    normalizer = max(abs(row[2]) for row in window)
    assert normalizer > 0
    OUT.mkdir(parents=True, exist_ok=False)
    selected = OUT / "selected_speed_j0.csv"
    with selected.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "original_excel_row",
                "relative_seconds",
                "Speed_J0_original",
                "raw_source_timestamp",
                "parsed_iso_timestamp",
            ]
        )
        writer.writerows(
            (n, str(t), str(v), original, stamp) for n, t, v, original, stamp in window
        )
    records = []
    times = [row[1] for row in window]
    for k in range(2000):
        t = F(k, 20)
        i = max(0, bisect.bisect_right(times, t) - 1)
        left = window[i]
        right = window[i + 1]
        value = left[2] + (right[2] - left[2]) * (t - left[1]) / (right[1] - left[1])
        score = round(value / normalizer * 10**6)
        assert abs(score) <= 10**6
        records.append((k, str(t), score, str(F(3, 800) * F(score, 10**6))))
    eta = OUT / "public_eta_50ms.csv"
    with eta.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["slot", "time_seconds", "normalized_score_1e6", "eta_exact"])
        writer.writerows(records)
    assert eta.read_bytes() == (HERE / "public_eta_50ms.csv").read_bytes()
    print(
        "Rebuilt 2,000 rows byte for byte. Source rows",
        window[0][0],
        window[-1][0],
        "rows scanned",
        total,
        "repaired",
        len(repaired),
        "invalid",
        len(invalid),
        "normalizer",
        normalizer,
    )


if __name__ == "__main__":
    main()
