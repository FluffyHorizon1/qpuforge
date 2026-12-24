#!/usr/bin/env python3
"""Fixture tests for the CI gate scripts (issue #86).

    python3 tests/test_ci_tools.py expected_fail
    python3 tests/test_ci_tools.py masking
    python3 tests/test_ci_tools.py policy

Run from the repository root. expected_fail drives tools/expected_fail_summary.py on
hand-written CTest projects and LastTest.log fixtures. masking checks
tools/check_reproducibility.py's masked and exact file comparison. policy builds a
temporary git repo that satisfies the provenance rules, then one file over the size limit.
That case must exit non-zero and print the size-limit line; printing the line and exiting 0 fails the test.
"""
import importlib.util
import json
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

# A sanitizer build as CMake registers it: the full trio DISABLED, the reduced trio enabled and slow.
REDUCED_TRIO = """\
add_test(gate_lines_measure_reduced "true")
add_test(gate_drive_crosstalk_reduced "true")
add_test(gate_coupler_t1_reduced "true")
set_tests_properties(gate_lines_measure_reduced PROPERTIES LABELS "gate;layout;measure;lines;slow")
set_tests_properties(gate_drive_crosstalk_reduced PROPERTIES LABELS "gate;expected_fail;hard;layout;crosstalk;slow")
set_tests_properties(gate_coupler_t1_reduced PROPERTIES LABELS "gate;expected_fail;hard;layout;coupler_t1;slow")
"""
SANITIZER = DISABLED + REDUCED_TRIO
REQUIRE = "--require-reduced-run"


def reduced_log(good):
    """The fixture log with each control-line test renamed to its reduced twin."""
    text = good
    for name in ("gate_lines_measure", "gate_drive_crosstalk", "gate_coupler_t1"):
        text = text.replace('"%s"' % name, '"%s_reduced"' % name)
        text = text.replace("Testing: %s\n" % name, "Testing: %s_reduced\n" % name)
        text = text.replace("[%s]" % name, "[%s_reduced]" % name)
    return text


def fail(message):
    print("FAIL", message, file=sys.stderr)
    return 1


def run_summary(ctest_body, log_name=None, log_text=None, args=()):
    work = tempfile.mkdtemp(prefix="qpuforge-ci-tools-")
    try:
        with open(os.path.join(work, "CTestTestfile.cmake"), "w", encoding="utf-8") as handle:
            handle.write(ctest_body)
        log_dir = os.path.join(work, "Testing", "Temporary")
        os.makedirs(log_dir)
        if log_text is None and log_name:
            log_text = open(os.path.join(DATA, log_name), encoding="utf-8").read()
        if log_text is not None:
            with open(os.path.join(log_dir, "LastTest.log"), "w", encoding="utf-8") as handle:
                handle.write(log_text)
        proc = subprocess.run(
            [sys.executable, SUMMARY, *args, work],
            check=False,
            capture_output=True,
            text=True,
        )
        return proc.returncode, proc.stdout, proc.stderr
    finally:
        shutil.rmtree(work, ignore_errors=True)


def strip_log_lines(text, prefix):
    return "".join(line for line in text.splitlines(keepends=True) if not line.startswith(prefix))


def test_expected_fail():
    good = open(os.path.join(DATA, "lasttest_with_expected_fail.log"), encoding="utf-8").read()
    code, out, err = run_summary(ENABLED, log_text=good)
    if code != 0:
        return fail("log with GATE_VIOLATION and expected_fail lines exited %d\n%s" % (code, err))
    if "GATE_VIOLATION drive_crosstalk" not in out or "expected_fail:" not in out:
        return fail("passing summary did not repeat the expected-fail lines")

    # Each required line on its own. Dropping either check in expected_fail_summary.py
    # lets that case exit 0, which this test rejects. A log missing both lines is not used.
    no_gate = strip_log_lines(good, "GATE_VIOLATION")
    code, out, err = run_summary(ENABLED, log_text=no_gate)
    gate_msgs = (
        "expected_fail_summary: gate_drive_crosstalk Passed without a GATE_VIOLATION line",
        "expected_fail_summary: gate_coupler_t1 Passed without a GATE_VIOLATION line",
    )
    if code == 0 or any(message not in err for message in gate_msgs) or "Passed without an expected_fail:" in err:
        return fail("missing GATE_VIOLATION did not fail with only that message (exit %d)\n%s" % (code, err))

    no_expect = strip_log_lines(good, "expected_fail:")
    code, out, err = run_summary(ENABLED, log_text=no_expect)
    expect_msgs = (
        "expected_fail_summary: gate_drive_crosstalk Passed without an expected_fail: line",
        "expected_fail_summary: gate_coupler_t1 Passed without an expected_fail: line",
    )
    if code == 0 or any(message not in err for message in expect_msgs) or "Passed without a GATE_VIOLATION" in err:
        return fail("missing expected_fail: did not fail with only that message (exit %d)\n%s" % (code, err))

    # PR asan job: the reduced trio is registered but excluded by -LE slow, so it is not in the log.
    code, out, err = run_summary(SANITIZER, None)
    if code != 0:
        return fail("disabled sanitizer gates with the reduced trio registered exited %d\n%s" % (code, err))
    if "Disabled under -fsanitize" not in out:
        return fail("disabled summary did not state the sanitizer reason")
    if "gate_drive_crosstalk_reduced\u0060: not run in this job" not in out:
        return fail("PR sanitizer summary did not report the reduced trio as not run\n" + out)

    # A sanitizer build without the reduced trio has no sanitizer coverage of the gates.
    code, out, err = run_summary(DISABLED, None)
    if code == 0 or "sanitizer build: reduced trio not registered: gate_lines_measure_reduced, " \
            "gate_drive_crosstalk_reduced, gate_coupler_t1_reduced" not in err:
        return fail("sanitizer build without the reduced trio did not fail (exit %d)\n%s" % (code, err))

    disabled_reduced = SANITIZER + 'set_tests_properties(gate_coupler_t1_reduced PROPERTIES DISABLED TRUE)\n'
    code, out, err = run_summary(disabled_reduced, None)
    if code == 0 or "sanitizer build: gate_coupler_t1_reduced is DISABLED" not in err:
        return fail("DISABLED reduced gate did not fail (exit %d)\n%s" % (code, err))

    # sanitizers-nightly: --require-reduced-run. The trio ran, so it passes with the reduced lines.
    rlog = reduced_log(good)
    code, out, err = run_summary(SANITIZER, log_text=rlog, args=(REQUIRE,))
    if code != 0:
        return fail("%s with the reduced trio in the log exited %d\n%s" % (REQUIRE, code, err))
    if "GATE_VIOLATION coupler_t1 GF-97" not in out or "gate_lines_measure_reduced\u0060 (reduced fixture" not in out:
        return fail("nightly summary did not repeat the reduced trio's lines\n" + out)

    # The trio silently skipped (e.g. -LE slow in the nightly job): fails, one message per test.
    code, out, err = run_summary(SANITIZER, log_text="", args=(REQUIRE,))
    skipped = [
        "expected_fail_summary: %s: %s did not run (no LastTest.log entry)" % (REQUIRE, name)
        for name in ("gate_lines_measure_reduced", "gate_drive_crosstalk_reduced", "gate_coupler_t1_reduced")
    ]
    if code == 0 or any(message not in err for message in skipped):
        return fail("%s with the reduced trio missing from the log did not fail (exit %d)\n%s" % (REQUIRE, code, err))
    code, out, err = run_summary(SANITIZER, None, args=(REQUIRE,))
    if code == 0 or "%s: no " % REQUIRE not in err:
        return fail("%s with no LastTest.log did not fail (exit %d)\n%s" % (REQUIRE, code, err))

    # Only one of the three ran.
    one = rlog.split("2/3 Testing:")[0]
    code, out, err = run_summary(SANITIZER, log_text=one, args=(REQUIRE,))
    if code == 0 or skipped[0] in err or any(message not in err for message in skipped[1:]):
        return fail("%s with only the reduced measure in the log did not fail on the two gates (exit %d)\n%s"
                    % (REQUIRE, code, err))

    # A reduced hard gate that ran without GATE_VIOLATION fails like the full gates do.
    code, out, err = run_summary(SANITIZER, log_text=strip_log_lines(rlog, "GATE_VIOLATION"), args=(REQUIRE,))
    if code == 0 or "gate_drive_crosstalk_reduced Passed without a GATE_VIOLATION line" not in err:
        return fail("reduced gate without GATE_VIOLATION did not fail (exit %d)\n%s" % (code, err))

    # The flag on a normal build is a misconfigured job, not a pass.
    code, out, err = run_summary(ENABLED, log_text=good, args=(REQUIRE,))
    if code == 0 or "%s needs a sanitizer build" % REQUIRE not in err:
        return fail("%s on a non-sanitizer build did not fail (exit %d)\n%s" % (REQUIRE, code, err))

    print(
        "expected_fail: both lines pass; each missing line fails on its own message; disabled sanitizer pass "
        "with the reduced trio registered; %s fails unless the reduced trio ran with its lines" % REQUIRE
    )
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
    # Rows of the surgery study from two runs: the second row's decode time gains a digit, so its column loses a space.
    sa = os.path.join(DATA, "a_surgery_study.txt")
    sb = os.path.join(DATA, "b_masked_surgery_study.txt")
    su = os.path.join(DATA, "b_unmasked_surgery_study.txt")
    if not module.compare_files("surgery decode times masked", sa, sb):
        return fail("surgery study rows that differ only in decode times and runtime did not match")
    if module.compare_files("surgery error count unmasked", sb, su):
        return fail("surgery study rows that differ in an error count were treated as equal")
    print("masking: the surgery study's decode times masked, its error counts not")
    ta = os.path.join(DATA, "text_a.txt")
    tb = os.path.join(DATA, "text_b_masked.txt")
    tu = os.path.join(DATA, "text_b_unmasked.txt")
    if not module.compare_files("text review-time masked", ta, tb):
        return fail("text files that differ only in the review-complete line and the time of a run did not match")
    if module.compare_files("text logical unmasked", ta, tu):
        return fail("text files that differ in the logical-error line were treated as equal")
    print("masking: runtime_s, review-complete lines and the time of a run masked; eps and logical-error lines not")
    return 0


def policy_repo(oversize):
    """A git repo whose policy check is clean, plus an optional file over the size limit.

    Every generated output from tools/results_policy.json is tracked, and results/PROVENANCE.md
    is the real one, so the only governed-file failure that can fire is the oversize file.
    """
    work = tempfile.mkdtemp(prefix="qpuforge-policy-")
    subprocess.run(["git", "init", "-q"], cwd=work, check=True)
    with open(os.path.join(ROOT, "tools", "results_policy.json"), encoding="utf-8") as handle:
        pol = json.load(handle)
    for rel in pol["generated_outputs"]:
        path = os.path.join(work, rel)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        open(path, "wb").close()
    prov = os.path.join(work, pol["provenance_file"])
    os.makedirs(os.path.dirname(prov), exist_ok=True)
    shutil.copy(os.path.join(ROOT, pol["provenance_file"]), prov)
    if oversize:
        path = os.path.join(work, "docs", "oversized.txt")
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "wb") as handle:
            handle.write(b"x" * (pol["max_file_bytes"] + 64))
    subprocess.run(["git", "add", "-A"], cwd=work, check=True)
    return work, pol


def run_policy(work):
    return subprocess.run(
        [sys.executable, REPRO, "policy"],
        cwd=work,
        check=False,
        capture_output=True,
        text=True,
    )


def test_policy():
    clean = None
    dirty = None
    try:
        clean, pol = policy_repo(False)
        proc = run_policy(clean)
        fail_lines = [line for line in proc.stdout.splitlines() if line.startswith("  FAIL ")]
        if proc.returncode != 0 or fail_lines or "RESULT: PASS" not in proc.stdout:
            return fail(
                "fixture without the oversize file did not pass (exit %d)\n%s" % (proc.returncode, proc.stdout)
            )
        shutil.rmtree(clean)
        clean = None

        dirty, pol = policy_repo(True)
        size = pol["max_file_bytes"] + 64
        expected = (
            "  FAIL docs/oversized.txt: %d bytes exceeds the %d byte limit (docs/RESULTS_POLICY.md, size limits)"
            % (size, pol["max_file_bytes"])
        )
        proc = run_policy(dirty)
        fail_lines = [line for line in proc.stdout.splitlines() if line.startswith("  FAIL ")]
        # Exit 0 with the warning printed is not a pass: the size limit has to fail the process.
        if proc.returncode == 0 or "RESULT: PASS" in proc.stdout:
            return fail("oversize file printed a warning but exited 0\n" + proc.stdout)
        if fail_lines != [expected] or "RESULT: FAIL" not in proc.stdout:
            return fail("expected only this line:\n%s\ngot:\n%s" % (expected, proc.stdout))
        print("policy: clean fixture passes; oversize file exits non-zero with the exact size-limit line")
        return 0
    finally:
        if clean:
            shutil.rmtree(clean, ignore_errors=True)
        if dirty:
            shutil.rmtree(dirty, ignore_errors=True)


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
