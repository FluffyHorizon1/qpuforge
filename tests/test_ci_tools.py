#!/usr/bin/env python3
"""Fixture tests for the CI gate scripts (issue #86).

    python3 tests/test_ci_tools.py expected_fail
    python3 tests/test_ci_tools.py masking
    python3 tests/test_ci_tools.py policy

Run from the repository root. expected_fail drives tools/expected_fail_summary.py on
hand-written CTest projects and LastTest.log fixtures. masking checks
tools/check_reproducibility.py's masked and exact file comparison. policy builds a
temporary git index whose governed file exceeds the size limit and requires a non-zero exit.
"""
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "tests", "data", "ci_tools")
SUMMARY = os.path.join(ROOT, "tools", "expected_fail_summary.py")
REPRO = os.path.join(ROOT, "tools", "check_reproducibility.py")

ENABLED = """\
add_test(gate_lines_measure "true")
add_test(gate_drive_crosstalk "true")
add_test(gate_coupler_t1 "true")
set_tests_properties(gate_lines_measure PROPERTIES LABELS "gate;layout;measure;lines")
set_tests_properties(gate_drive_crosstalk PROPERTIES LABELS "gate;expected_fail;hard;layout;crosstalk")
set_tests_properties(gate_coupler_t1 PROPERTIES LABELS "gate;expected_fail;hard;layout;coupler_t1")
"""

DISABLED = """\
add_test(gate_lines_measure "true")
add_test(gate_drive_crosstalk "true")
add_test(gate_coupler_t1 "true")
set_tests_properties(gate_lines_measure PROPERTIES LABELS "gate;layout;measure;lines;sanitizer_disabled" DISABLED TRUE)
set_tests_properties(gate_drive_crosstalk PROPERTIES LABELS "gate;expected_fail;hard;layout;crosstalk;sanitizer_disabled" DISABLED TRUE)
set_tests_properties(gate_coupler_t1 PROPERTIES LABELS "gate;expected_fail;hard;layout;coupler_t1;sanitizer_disabled" DISABLED TRUE)
"""


def fail(message):
    print("FAIL", message, file=sys.stderr)
    return 1


def run_summary(ctest_body, log_name):
    work = tempfile.mkdtemp(prefix="qpuforge-ci-tools-")
    try:
        with open(os.path.join(work, "CTestTestfile.cmake"), "w", encoding="utf-8") as handle:
            handle.write(ctest_body)
        log_dir = os.path.join(work, "Testing", "Temporary")
        os.makedirs(log_dir)
        if log_name:
            shutil.copy(os.path.join(DATA, log_name), os.path.join(log_dir, "LastTest.log"))
        proc = subprocess.run(
            [sys.executable, SUMMARY, work],
            check=False,
            capture_output=True,
            text=True,
        )
        return proc.returncode, proc.stdout, proc.stderr
    finally:
        shutil.rmtree(work, ignore_errors=True)


def test_expected_fail():
    code, out, err = run_summary(ENABLED, "lasttest_with_expected_fail.log")
    if code != 0:
        return fail("log with GATE_VIOLATION and expected_fail lines exited %d\n%s" % (code, err))
    if "GATE_VIOLATION drive_crosstalk" not in out or "expected_fail:" not in out:
        return fail("passing summary did not repeat the expected-fail lines")
    code, out, err = run_summary(ENABLED, "lasttest_without_expected_fail.log")
    if code == 0:
        return fail("log without expected_fail lines exited 0")
    if "GATE_VIOLATION" not in err and "expected_fail:" not in err:
        return fail("missing-line failure did not name the absent lines:\n" + err)
    code, out, err = run_summary(DISABLED, None)
    if code != 0:
        return fail("disabled sanitizer gates exited %d\n%s" % (code, err))
    if "Disabled under -fsanitize" not in out:
        return fail("disabled summary did not state the sanitizer reason")
    print("expected_fail: with lines pass, without lines fail, disabled sanitizer pass")
    return 0


def load_repro():
    spec = importlib.util.spec_from_file_location("check_reproducibility", REPRO)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_masking():
    module = load_repro()
    a = os.path.join(DATA, "masked_a.json")
    b = os.path.join(DATA, "masked_b.json")
    u = os.path.join(DATA, "unmasked_b.json")
    if not module.compare_files("json runtime_s masked", a, b):
        return fail("JSON files that differ only in runtime_s and provenance date did not match")
    if module.compare_files("json eps unmasked", a, u):
        return fail("JSON files that differ in eps were treated as equal")
    if module.compare_files("json exact", a, b, "exact"):
        return fail("exact mode masked a runtime_s difference")
    ta = os.path.join(DATA, "text_a.txt")
    tb = os.path.join(DATA, "text_b_masked.txt")
    tu = os.path.join(DATA, "text_b_unmasked.txt")
    if not module.compare_files("text review-time masked", ta, tb):
        return fail("text files that differ only in the review-complete line did not match")
    if module.compare_files("text logical unmasked", ta, tu):
        return fail("text files that differ in the logical-error line were treated as equal")
    print("masking: runtime_s and review-complete lines masked; eps and logical-error lines not")
    return 0


def test_policy():
    work = tempfile.mkdtemp(prefix="qpuforge-policy-")
    try:
        subprocess.run(["git", "init", "-q"], cwd=work, check=True)
        os.makedirs(os.path.join(work, "docs"))
        os.makedirs(os.path.join(work, "results"))
        big = os.path.join(work, "docs", "oversized.txt")
        with open(big, "wb") as handle:
            handle.write(b"x" * (1024 * 1024 + 64))
        with open(os.path.join(work, "results", "PROVENANCE.md"), "w", encoding="utf-8") as handle:
            handle.write("fixture provenance\n")
        subprocess.run(["git", "add", "-A"], cwd=work, check=True)
        proc = subprocess.run(
            [sys.executable, REPRO, "policy"],
            cwd=work,
            check=False,
            capture_output=True,
            text=True,
        )
        if proc.returncode == 0:
            return fail("oversized governed file exited 0\n" + proc.stdout)
        combined = proc.stdout + proc.stderr
        if "exceeds" not in combined:
            return fail("non-zero policy exit did not report the size limit:\n" + combined)
        print("policy: oversized docs/oversized.txt exits non-zero")
        return 0
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    tests = {
        "expected_fail": test_expected_fail,
        "masking": test_masking,
        "policy": test_policy,
    }
    if which == "all":
        chosen = list(tests)
    elif which not in tests:
        return fail("unknown suite " + which)
    else:
        chosen = [which]
    rc = 0
    for name in chosen:
        rc |= tests[name]()
    return rc


if __name__ == "__main__":
    sys.exit(main())
