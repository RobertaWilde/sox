#!/usr/bin/env python3

import json
import math
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import wave

ROOT = Path(__file__).resolve().parents[1]
SOX = Path(os.environ.get("PHASEALIGN_BIN", str(ROOT / "src" / "sox")))


def write_wav(path, frames, rate=44100, channels=1, frequency=440.0,
              phase=0.0, gain=0.8):
    with wave.open(str(path), "wb") as wav:
        wav.setnchannels(channels)
        wav.setsampwidth(2)
        wav.setframerate(rate)
        data = bytearray()
        for index in range(frames):
            time = index / rate
            value = gain * math.sin(2.0 * math.pi * frequency * time + phase)
            sample = int(round(max(-1.0, min(1.0, value)) * 32767.0))
            data.extend(struct.pack("<h", sample))
        wav.writeframes(bytes(data))


def read_wav_info(path):
    with wave.open(str(path), "rb") as wav:
        return {
            "channels": wav.getnchannels(),
            "rate": wav.getframerate(),
            "frames": wav.getnframes(),
        }


def run_sox(*arguments):
    command = [str(SOX), "-q", *arguments]
    result = subprocess.run(command, text=True, capture_output=True)
    if result.returncode != 0:
        raise AssertionError(
            "command failed: {}\nstdout:\n{}\nstderr:\n{}".format(
                " ".join(command), result.stdout, result.stderr
            )
        )
    return result


def read_csv_rows(path):
    text = Path(path).read_text(encoding="utf-8")
    lines = text.splitlines()
    assert lines[0] == (
        "track,frame,phase,reference_phase,channel,correction,"
        "magnitude,aligned_phase"
    ), lines[0]
    return lines[1:]


def expected_output_frames(input_frames, frame_size, hop_size, speed):
    frame_count = (input_frames - 1) // hop_size + 1 if input_frames else 0
    if frame_count == 0:
        return 0
    position = math.floor((frame_count - 1) * hop_size / speed + 0.5)
    return position + frame_size


def test_locked_alignment(directory):
    reference = directory / "align-reference.wav"
    offset = directory / "align-offset.wav"
    output = directory / "align.mix.wav"
    table = directory / "align.table.csv"
    report = directory / "align.report.json"
    write_wav(reference, 2 * 44100, phase=0.0)
    write_wav(offset, 2 * 44100, phase=0.7)

    run_sox(
        "-M", str(reference), str(offset), str(output),
        "phasealign", "-r", "1.25", "-f", "1024", "-H", "512",
        "-t", str(table), "-d", str(report),
    )

    rows = read_csv_rows(table)
    report_data = json.loads(report.read_text(encoding="utf-8"))
    info = read_wav_info(output)
    expected_rows = 2 * ((2 * 44100 - 1) // 512 + 1)
    expected_frames = expected_output_frames(2 * 44100, 1024, 512, 1.25)
    assert len(rows) == expected_rows, (len(rows), expected_rows)
    assert report_data["before"]["rmse_rad"] > 0.1
    assert report_data["after"]["rmse_rad"] < 1.0e-6
    assert report_data["phase_improvement_db"] > 100.0
    assert info["channels"] == 2 and info["rate"] == 44100
    assert info["frames"] == expected_frames, (info, expected_frames)
    print("[e2e] phase-locked multi-track alignment")
    print("  rows={} after_rmse={:.3e}".format(
        len(rows), report_data["after"]["rmse_rad"]))


def test_ratio_one(directory):
    first = directory / "one-first.wav"
    second = directory / "one-second.wav"
    output = directory / "ratio-one.wav"
    table = directory / "ratio-one.table.csv"
    report = directory / "ratio-one.report.json"
    frames = 22050
    write_wav(first, frames, phase=0.0)
    write_wav(second, frames, phase=0.3)

    run_sox(
        "-M", str(first), str(second), str(output),
        "phasealign", "-r", "1.0", "-t", str(table), "-d", str(report),
    )

    rows = read_csv_rows(table)
    report_data = json.loads(report.read_text(encoding="utf-8"))
    info = read_wav_info(output)
    assert len(rows) == 88, len(rows)
    assert info["frames"] == frames, info
    assert report_data["after"]["rmse_rad"] == report_data["before"]["rmse_rad"]
    assert report_data["phase_improvement_db"] == 0.0
    print("[e2e] speed ratio 1 passthrough boundary")


def test_empty_track(directory):
    full = directory / "empty-full.wav"
    empty = directory / "empty-track.wav"
    output = directory / "empty-track.mix.wav"
    table = directory / "empty-track.table.csv"
    report = directory / "empty-track.report.json"
    only_empty = directory / "only-empty.wav"
    only_output = directory / "only-empty.mix.wav"
    only_table = directory / "only-empty.table.csv"
    only_report = directory / "only-empty.report.json"

    write_wav(full, 22050, phase=0.1)
    write_wav(empty, 0)
    write_wav(only_empty, 0)

    run_sox(
        "-M", str(full), str(empty), str(output),
        "phasealign", "-r", "1.25", "-f", "1024", "-H", "512",
        "-t", str(table), "-d", str(report),
    )
    rows = read_csv_rows(table)
    report_data = json.loads(report.read_text(encoding="utf-8"))
    empty_rows = [row for row in rows if row.split(",", 1)[0] == "1"]
    assert len(rows) == 88, len(rows)
    assert len(empty_rows) == 44, len(empty_rows)
    assert report_data["active_rows"] == 44
    assert report_data["after"]["rmse_rad"] < 1.0e-6
    assert read_wav_info(output)["frames"] == expected_output_frames(
        22050, 1024, 512, 1.25)

    run_sox(
        "-M", str(only_empty), str(only_output),
        "phasealign", "-r", "1.25",
        "-t", str(only_table), "-d", str(only_report),
    )
    only_rows = read_csv_rows(only_table)
    only_report_data = json.loads(only_report.read_text(encoding="utf-8"))
    assert len(only_rows) == 1, only_rows
    assert only_report_data["active_rows"] == 0
    assert read_wav_info(only_output)["frames"] == 0
    print("[e2e] empty track boundary")
    print("  empty table rows={}".format(len(empty_rows)))


def test_different_lengths(directory):
    short = directory / "length-short.wav"
    medium = directory / "length-medium.wav"
    long = directory / "length-long.wav"
    output = directory / "different-lengths.wav"
    table = directory / "different-lengths.table.csv"
    report = directory / "different-lengths.report.json"
    write_wav(short, 11025, phase=0.05, frequency=392.0)
    write_wav(medium, 22050, phase=0.2, frequency=392.0)
    write_wav(long, 44100, phase=0.4, frequency=392.0)

    run_sox(
        "-M", str(short), str(medium), str(long), str(output),
        "phasealign", "-r", "1.25", "-f", "1024", "-H", "512",
        "-t", str(table), "-d", str(report),
    )

    rows = read_csv_rows(table)
    info = read_wav_info(output)
    assert len(rows) == 261, len(rows)
    assert info["channels"] == 3
    assert info["frames"] == 36250, info
    print("[e2e] different track lengths")
    print("  table_rows={} output_frames={}".format(len(rows), info["frames"]))


def test_extreme_ratios(directory):
    source = directory / "extreme.wav"
    write_wav(source, 4096, frequency=440.0, phase=0.1)
    cases = [
        ("100", 296),
        ("0.01", 403456),
        ("100000", 256),
    ]
    for speed, expected_frames in cases:
        output = directory / "extreme-{}.wav".format(speed.replace(".", "_"))
        table = directory / "extreme-{}.csv".format(speed.replace(".", "_"))
        report = directory / "extreme-{}.json".format(speed.replace(".", "_"))
        run_sox(
            str(source), str(output), "phasealign",
            "-r", speed, "-f", "256", "-H", "64",
            "-t", str(table), "-d", str(report),
        )
        info = read_wav_info(output)
        assert info["frames"] == expected_frames, (
            speed, info["frames"], expected_frames)
        report_data = json.loads(report.read_text(encoding="utf-8"))
        assert math.isfinite(report_data["before"]["rmse_rad"])
        print("[e2e] extreme speed {} -> {} frames".format(
            speed, info["frames"]))


def main():
    if not SOX.exists():
        print("missing SoX binary: {}".format(SOX), file=sys.stderr)
        return 2
    with tempfile.TemporaryDirectory(prefix="phasealign-e2e-") as name:
        directory = Path(name)
        test_locked_alignment(directory)
        test_ratio_one(directory)
        test_empty_track(directory)
        test_different_lengths(directory)
        test_extreme_ratios(directory)
    print("phasealign E2E checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
