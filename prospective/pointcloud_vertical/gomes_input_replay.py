"""Replay the archived Gomes paired-layer input with an independent CSV parser.

No models are fitted.  Raw annotation rows are counted only when their published
position equals the unique archive-membership position.  Conflicting positions
are excluded, never reassigned.  Archived WAV presence is not recorder uptime.

Extract results/archives/V7_GOMES_INPUTS.zip into results/pointcloud_v7_inputs.
Alternatively pass --raw-dir (the exact Zenodo v2 CSVs) and --checked-dir (the
pinned batter archive extracts).  No network requests or audio downloads are made.
"""

from __future__ import annotations

import argparse
import collections
import csv
import datetime as dt
import gzip
import hashlib
import io
import json
from pathlib import Path
import re


SOURCE_COMMIT = "2e48cfff61e1244b5137a1a985465f4eb86d4862"
SOURCE_PREFIX = (
    "prospective/macro_community_fd/wing_call_transfer/foraging_transfer/"
    "lagged_activity/"
)
ROSTER = {
    "corbre": "cormura_brevirostris",
    "myorip": "myotis_riparius",
    "perkap": "peropteryx_kappleri",
    "permac": "peropteryx_macrotis",
    "sacbil": "saccopteryx_bilineata",
    "saclep": "saccopteryx_leptura",
}
RAW_SHA256 = {
    "Bats.csv": "5e09a20dbc80d9405f522a576d42f85c4b8f0a19d35dda8c50f8a26135b0fa14",
    "Bats_Unconsolidated.csv": "2fc73130d23ae4bbc173ce2c7d92bad50a171eb8887b9af64d1f22d88d26a902",
}
CHECKED_BLOBS = {
    "file_positions.csv.gz": "b95537013559898fc7dc391c6f24c2fbc582303a",
    "archived_hours.csv": "7327b917b8920796ef231546e54cf4041e9cb906",
    "recording_checked/paired_windows.csv.gz": "3e46cc068927af121028775334eda98d9fb58029",
    "recording_audit.json": "ab459adf218865fcbd0d1a4cec256c1591a6111d",
    "recording_checked/audit.json": "5989d2b738087ca8bf203280c161719936ec8717",
}


def expect(condition, message):
    if not condition:
        raise ValueError(message)


def git_blob(data):
    return hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()


def read_csv(data, compressed=False):
    if compressed:
        data = gzip.decompress(data)
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def exact_int(value):
    x = float(value)
    expect(x >= 0 and x.is_integer(), f"Not a nonnegative integer: {value}")
    return int(x)


def night_key(time, station):
    night = time.date() - dt.timedelta(days=int(time.hour < 12))
    return station, night.isoformat(), time.hour


def replay(raw_dir, checked_dir):
    receipts = {}
    raw_bytes, checked_bytes = {}, {}
    for name, digest in RAW_SHA256.items():
        data = (raw_dir / name).read_bytes()
        expect(hashlib.sha256(data).hexdigest() == digest, f"Raw SHA mismatch: {name}")
        raw_bytes[name] = data
        receipts[name] = {
            "bytes": len(data), "sha256": digest,
            "url": "https://zenodo.org/records/4265167/files/" + name,
        }
    for name, digest in CHECKED_BLOBS.items():
        data = (checked_dir / name).read_bytes()
        expect(git_blob(data) == digest, f"Git blob mismatch: {name}")
        checked_bytes[name] = data
        receipts[name] = {
            "bytes": len(data), "git_blob": digest,
            "sha256": hashlib.sha256(data).hexdigest(),
            "source_path": SOURCE_PREFIX + name,
        }

    published = read_csv(raw_bytes["Bats.csv"])
    annotation = read_csv(raw_bytes["Bats_Unconsolidated.csv"])
    labels = read_csv(checked_bytes["file_positions.csv.gz"], compressed=True)
    hours = read_csv(checked_bytes["archived_hours.csv"])
    archived = [
        row for row in read_csv(
            checked_bytes["recording_checked/paired_windows.csv.gz"], compressed=True
        ) if row["landscape"] == "Nouragues"
    ]

    # Build the original paired row support from explicitly published rows.
    # This does not manufacture a zero for a missing detector or species row.
    published_counts = {}
    original_support = collections.defaultdict(set)
    for row in published:
        code, hour = row["Bat"], int(row["HOUR"])
        if code not in ROSTER or hour in (6, 18):
            continue
        date = dt.datetime.strptime(row["Date"], "%m/%d/%Y").date()
        expect(date.day == int(row["DAY"]), "Published day/date disagree")
        station, layer = row["Tower"], row["Canopy"]
        expect(station in ("red", "green") and layer in ("above", "below"), "Bad position")
        window = (station, date.isoformat(), hour)
        key = window + (ROSTER[code], layer)
        expect(key not in published_counts, "Duplicate published count key")
        published_counts[key] = exact_int(row["Number"])
        original_support[window].add((ROSTER[code], layer))
    required = {(species, layer) for species in ROSTER.values() for layer in ("above", "below")}
    original_windows = {window for window, support in original_support.items() if support == required}
    expect(len(original_windows) == 134, "Published paired-hour support differs")

    label_map = {}
    for row in labels:
        key = row["file"], row["position"]
        expect(key not in label_map, "Duplicate file/position in archived crosswalk")
        unique = row["position"] == row["archive_positions"]
        expect(row["unique_match"] in ("True", "False"), "Unrecognized boolean")
        expect(unique == (row["unique_match"] == "True"), "Stored unique_match differs from literal equality")
        label_map[key] = row["archive_positions"], unique

    # WAV existence is used only as the prior archive's hour-support rule.
    # It is not a recording-minute denominator or a detection correction.
    hour_keys = set()
    wav_support = collections.defaultdict(set)
    for row in hours:
        time = dt.datetime.fromisoformat(row["time"])
        position = row["position"]
        layer, station = position.split(".")
        expect((position, time) not in hour_keys, "Duplicate archived hour key")
        hour_keys.add((position, time))
        expect(exact_int(row["wav_files"]) > 0, "Archived support must have a WAV")
        wav_support[night_key(time, station)].add(layer)
    recorded_windows = {window for window, support in wav_support.items() if support == {"above", "below"}}
    selected_windows = original_windows & recorded_windows
    expect(len(selected_windows) == 124, "Corrected paired-hour support differs")

    original_events = collections.Counter()
    corrected_events = collections.Counter()
    corrected_buzz = collections.Counter()
    file_annotation_positions = collections.defaultdict(set)
    all_position_crosswalk = collections.Counter()
    excluded_selected_focal = collections.Counter()
    for row in annotation:
        filename, position = row["IN.FILE"], row["Position_color"]
        match = re.search(r"(\d{8}_\d{6})", filename)
        expect(match is not None, "Timestamp missing from filename")
        time = dt.datetime.strptime(match.group(1), "%Y%m%d_%H%M%S")
        recorded_time = dt.datetime.strptime(row["DATE"] + " " + row["TIME"], "%d/%m/%Y %H:%M:%S")
        expect(time == recorded_time and time.hour == int(row["HOUR"]), "Timestamp fields disagree")
        expect(row["buzz"] in ("yes", "no"), "Invalid buzz label")
        expect((filename, position) in label_map, "Annotation absent from archived crosswalk")
        archive_position, unique = label_map[(filename, position)]
        file_annotation_positions[filename].add(position)
        all_position_crosswalk[(position, archive_position)] += 1
        code = row["MANUAL_ID"].lower()
        if code not in ROSTER or time.hour in (6, 18):
            continue
        layer, station = position.split(".")
        window = night_key(time, station)
        key = window + (ROSTER[code], layer)
        original_events[key] += 1
        if window not in selected_windows:
            continue
        if unique:
            corrected_events[key] += 1
            corrected_buzz[key] += int(row["buzz"] == "yes")
        else:
            excluded_selected_focal[layer] += 1
            excluded_selected_focal["buzz_" + layer] += int(row["buzz"] == "yes")

    expect(set(original_events) <= set(published_counts), "Raw focal events fall outside published support")
    for key, count in published_counts.items():
        expect(original_events[key] == count, "Original annotations do not reproduce published counts")

    expected_keys = {window + (species,) for window in selected_windows for species in ROSTER.values()}
    archived_map = {}
    fields = {"low": "below", "high": "above", "buzz_low": "below", "buzz_high": "above"}
    value_checks = 0
    totals = collections.Counter()
    nonzero = 0
    for row in archived:
        key = (row["station"], row["date"], int(row["hour"]), row["species"])
        expect(key not in archived_map, "Duplicate corrected panel row")
        archived_map[key] = row
        for field, layer in fields.items():
            source = corrected_buzz if field.startswith("buzz_") else corrected_events
            reconstructed = source[key + (layer,)]
            expect(reconstructed == exact_int(row[field]), f"Corrected value mismatch: {key}, {field}")
            totals[field] += reconstructed
            value_checks += 1
        nonzero += int(exact_int(row["low"]) + exact_int(row["high"]) > 0)
    expect(set(archived_map) == expected_keys, "Corrected input keys differ from rebuilt support")
    expect(len(archived_map) == 744, "Corrected input must contain six taxa x 124 hours")

    prior_audit = json.loads(checked_bytes["recording_checked/audit.json"])
    excluded = {
        "low": excluded_selected_focal["below"],
        "high": excluded_selected_focal["above"],
        "buzz_low": excluded_selected_focal["buzz_below"],
        "buzz_high": excluded_selected_focal["buzz_above"],
    }
    expect(excluded == prior_audit["excluded_annotations_at_retained_hours"], "Excluded-row replay differs")
    original_audit = json.loads(checked_bytes["recording_audit.json"])
    crosswalk_rows = [
        {"source": key[0], "archived": key[1], "rows": count}
        for key, count in sorted(all_position_crosswalk.items())
    ]
    expect(crosswalk_rows == original_audit["position_crosswalk"], "Global source-position census differs")
    two_positions = sum(len(values) > 1 for values in file_annotation_positions.values())
    expect(two_positions == original_audit["files_labeled_in_two_positions"], "Duplicate-position file census differs")

    return {
        "status": "EXACT_INDEPENDENT_INPUT_REPLAY",
        "analysis_fitted": False,
        "source_commit": SOURCE_COMMIT,
        "source_repository": "zuizui0223/batter",
        "raw_source_doi": "10.5281/zenodo.4265167",
        "archive_membership_source_doi": "10.5281/zenodo.13883739",
        "implementation": "stdlib csv/Counter/datetime; no calls to original pandas preparation functions",
        "inputs": receipts,
        "raw_annotation_rows": len(annotation),
        "raw_hourly_rows": len(published),
        "original_count_checks": len(published_counts),
        "annotation_timestamp_checks": len(annotation),
        "crosswalk_key_checks": len(label_map),
        "published_paired_hours": len(original_windows),
        "retained_paired_hours": len(selected_windows),
        "retained_nights": len({key[1] for key in selected_windows}),
        "retained_towers": sorted({key[0] for key in selected_windows}),
        "species": list(ROSTER.values()),
        "corrected_panel_rows": len(archived_map),
        "nonzero_focal_panel_rows": nonzero,
        "corrected_value_checks": value_checks,
        "maximum_absolute_count_difference": 0,
        "corrected_totals": dict(totals),
        "excluded_annotations_at_retained_hours": excluded,
        "files_labeled_in_two_positions": two_positions,
        "position_crosswalk": crosswalk_rows,
        "limitations": [
            "Existing same-campaign archive; this is not an independent biological replication.",
            "Position conflicts are excluded, not assigned to a new tower or layer.",
            "Archive membership is not proof of the true field deployment position.",
            "Presence of WAV files in both layers is not evidence of equal or continuous recorder uptime.",
            "No audio content re-identification, ZIP central-directory re-extraction, or detection-volume calibration.",
            "Explicit published rows define allowed zero counts; no absent detector row is converted to zero.",
        ],
    }


def main():
    default_intake = Path(__file__).resolve().parents[2] / "results" / "pointcloud_v7_inputs"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, default=default_intake / "raw")
    parser.add_argument("--checked-dir", type=Path, default=default_intake / "checked")
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("V7_INPUT_READBACK.json"))
    args = parser.parse_args()
    result = replay(args.raw_dir, args.checked_dir)
    args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    print(json.dumps({key: result[key] for key in (
        "status", "corrected_panel_rows", "retained_paired_hours", "retained_nights",
        "corrected_value_checks", "original_count_checks", "maximum_absolute_count_difference",
        "corrected_totals", "excluded_annotations_at_retained_hours",
    )}, ensure_ascii=False))


if __name__ == "__main__":
    main()
