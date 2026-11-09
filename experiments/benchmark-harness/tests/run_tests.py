#!/usr/bin/env python3
"""Toy-data tests for the benchmark harness.

Every script here turns a number into a paper claim, so each one is tested on
data where the answer is known by hand. Run with:

    python3 experiments/benchmark-harness/tests/run_tests.py
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def run(script, *args, **kwargs):
    return subprocess.run(
        [sys.executable, os.path.join(ROOT, script)] + list(args),
        capture_output=True,
        text=True,
        **kwargs,
    )


class SampleRegionsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.fai = os.path.join(self.tmp.name, "toy.fa.fai")
        with open(self.fai, "w") as handle:
            handle.write("chr1\t10000\t6\t60\t61\n")
            handle.write("chr2\t500\t12000\t60\t61\n")

    def test_same_seed_gives_the_same_regions(self):
        first = run("sample_regions.py", self.fai, "--length", "1000", "--count", "5", "--seed", "7")
        second = run("sample_regions.py", self.fai, "--length", "1000", "--count", "5", "--seed", "7")
        self.assertEqual(first.returncode, 0, first.stderr)
        self.assertEqual(first.stdout, second.stdout)

    def test_a_different_seed_gives_different_regions(self):
        first = run("sample_regions.py", self.fai, "--length", "1000", "--count", "5", "--seed", "7")
        other = run("sample_regions.py", self.fai, "--length", "1000", "--count", "5", "--seed", "8")
        self.assertNotEqual(first.stdout, other.stdout)

    def test_regions_stay_inside_their_sequence(self):
        result = run("sample_regions.py", self.fai, "--length", "400", "--count", "40", "--seed", "1")
        self.assertEqual(result.returncode, 0, result.stderr)
        sizes = {"chr1": 10000, "chr2": 500}
        rows = [line.split("\t") for line in result.stdout.strip().splitlines()]
        self.assertEqual(len(rows), 40)
        for name, start, end, label in rows:
            start, end = int(start), int(end)
            self.assertGreaterEqual(start, 0)
            self.assertLessEqual(end, sizes[name], f"{label} runs past its sequence")
            self.assertEqual(end - start, 400)
            self.assertEqual(label, f"{name}:{start}-{end}")

    def test_a_short_sequence_is_skipped_not_truncated(self):
        result = run("sample_regions.py", self.fai, "--length", "1000", "--count", "3", "--seed", "3")
        names = {line.split("\t")[0] for line in result.stdout.strip().splitlines()}
        self.assertEqual(names, {"chr1"}, "chr2 is 500 bp and cannot host a 1000 bp region")

    def test_no_sequence_is_long_enough_is_an_error(self):
        result = run("sample_regions.py", self.fai, "--length", "20000", "--count", "1", "--seed", "1")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("at least", result.stderr)

    def test_a_region_below_the_impg_minimum_is_refused(self):
        result = run("sample_regions.py", self.fai, "--length", "100", "--count", "1", "--seed", "1")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("min-length", result.stderr)


class AuditExactlyOnceTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.fai = self.path("toy.fa.fai")
        with open(self.fai, "w") as handle:
            handle.write("chr1\t100\t0\t60\t61\n")
            handle.write("chr2\t50\t0\t60\t61\n")

    def path(self, name):
        return os.path.join(self.tmp.name, name)

    def bed(self, rows):
        path = self.path("partitions.bed")
        with open(path, "w") as handle:
            handle.write("\n".join(rows) + "\n")
        return path

    def test_exact_cover_passes(self):
        bed = self.bed(["chr1\t0\t60\tp1", "chr1\t60\t100\tp2", "chr2\t0\t50\tp1"])
        result = run("audit_exactly_once.py", self.fai, bed)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("uncovered bp:         0", result.stdout)
        self.assertIn("double-owned bp:      0", result.stdout)

    def test_a_gap_fails_and_is_reported(self):
        bed = self.bed(["chr1\t0\t40\tp1", "chr1\t60\t100\tp1", "chr2\t0\t50\tp1"])
        result = run("audit_exactly_once.py", self.fai, bed)
        self.assertEqual(result.returncode, 1)
        self.assertIn("uncovered bp:         20", result.stdout)
        self.assertIn("chr1: 20 uncovered", result.stdout)

    def test_a_double_owner_fails_and_is_reported(self):
        bed = self.bed(["chr1\t0\t60\tp1", "chr1\t50\t100\tp2", "chr2\t0\t50\tp1"])
        result = run("audit_exactly_once.py", self.fai, bed)
        self.assertEqual(result.returncode, 1)
        self.assertIn("double-owned bp:      10", result.stdout)

    def test_an_uncovered_tail_is_counted(self):
        bed = self.bed(["chr1\t0\t100\tp1", "chr2\t0\t30\tp1"])
        result = run("audit_exactly_once.py", self.fai, bed)
        self.assertEqual(result.returncode, 1)
        self.assertIn("uncovered bp:         20", result.stdout)
        self.assertIn("chr2: 20 uncovered", result.stdout)

    def test_reversed_rows_are_normalised(self):
        bed = self.bed(["chr1\t60\t0\tp1", "chr1\t60\t100\tp2", "chr2\t0\t50\tp1"])
        result = run("audit_exactly_once.py", self.fai, bed)
        self.assertEqual(result.returncode, 0, result.stdout)

    def test_an_unknown_sequence_fails(self):
        bed = self.bed(["chr1\t0\t100\tp1", "chr2\t0\t50\tp1", "chrX\t0\t10\tp1"])
        result = run("audit_exactly_once.py", self.fai, bed)
        self.assertEqual(result.returncode, 1)
        self.assertIn("chrX", result.stdout)

    def test_json_report_carries_the_numbers(self):
        bed = self.bed(["chr1\t0\t40\tp1", "chr1\t60\t100\tp1", "chr2\t0\t50\tp1"])
        out = self.path("report.json")
        run("audit_exactly_once.py", self.fai, bed, "--json", out, "--per-partition")
        with open(out) as handle:
            report = json.load(handle)
        self.assertEqual(report["uncovered_bp"], 20)
        self.assertEqual(report["total_bp"], 150)
        self.assertEqual(report["partition_sizes"]["p1"], 130)


class RunTimedTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def path(self, name):
        return os.path.join(self.tmp.name, name)

    def test_records_wall_time_and_peak_rss(self):
        out = self.path("t.json")
        result = run("run_timed.py", out, "--", "sh", "-c", "sleep 0.3; echo hello; echo oops >&2")
        self.assertEqual(result.returncode, 0, result.stderr)
        with open(out) as handle:
            record = json.load(handle)
        self.assertEqual(record["exit_code"], 0)
        self.assertIn("wall_seconds", record)
        self.assertGreater(record["wall_seconds"], 0.25)
        self.assertGreater(record["max_rss_kb"], 0)
        self.assertEqual(record["stdout_lines"], 1)
        self.assertEqual(record["stderr_lines"], 1)
        self.assertEqual(record["argv"][0], "sh")

    def test_the_command_stderr_does_not_mix_with_the_time_report(self):
        out = self.path("t.json")
        run("run_timed.py", out, "--", "sh", "-c", "echo only-stderr >&2")
        with open(out) as handle:
            record = json.load(handle)
        self.assertEqual(record["stdout_lines"], 0)
        with open(record["stderr_path"]) as handle:
            self.assertEqual(handle.read().strip(), "only-stderr")

    def test_a_failing_command_keeps_its_exit_code(self):
        out = self.path("t.json")
        result = run("run_timed.py", out, "--", "sh", "-c", "exit 3")
        self.assertEqual(result.returncode, 3)
        with open(out) as handle:
            self.assertEqual(json.load(handle)["exit_code"], 3)

    def test_the_binary_identity_is_recorded(self):
        out = self.path("t.json")
        run("run_timed.py", out, "--", "sh", "-c", "true")
        with open(out) as handle:
            record = json.load(handle)
        self.assertTrue(record["executable"])
        self.assertRegex(record["executable_sha256"] or "", r"^[0-9a-f]{64}$")

    def test_a_missing_command_fails_loudly(self):
        out = self.path("t.json")
        result = run("run_timed.py", out, "--", "definitely-not-a-command-xyz")
        self.assertNotEqual(result.returncode, 0)
        with open(out) as handle:
            self.assertNotEqual(json.load(handle)["exit_code"], 0)

    def test_no_command_is_an_error(self):
        result = run("run_timed.py", self.path("t.json"))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("no command", result.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
