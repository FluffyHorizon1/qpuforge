#!/usr/bin/env python3
"""Show expected-fail CTest gates so a green run is not read as thresholds met.

Reads `ctest --show-only=json-v1` and, when the hard gates ran, Testing/Temporary/LastTest.log.
Prints a summary on stdout. When GITHUB_STEP_SUMMARY is set, appends the same text there.

The two control-line hard gates (gate_drive_crosstalk, gate_coupler_t1) must either:

* be DISABLED and labelled sanitizer_disabled (the -fsanitize builds), or
* have Passed in LastTest.log with a GATE_VIOLATION line and an expected_fail: line.

gate_lines_measure must be registered, and either disabled the same way or Passed.

In a sanitizer build (the three control-line tests DISABLED) the reduced trio
(gate_lines_measure_reduced, gate_drive_crosstalk_reduced, gate_coupler_t1_reduced) must be
registered, enabled and labelled slow, or the sanitizer coverage of the gates is gone. The PR
asan job excludes slow, so by default the reduced trio is only reported if it ran. With
--require-reduced-run (sanitizers-nightly) each of the three must have Passed in LastTest.log,
and the two reduced hard gates must print GATE_VIOLATION and expected_fail: lines, so a
nightly run that silently skipped them fails here.
Other expected_fail tests that appear in the log are reported. They are not required
to be present, so a partial local ctest still checks the control-line gates.
"""

import json
import os
import re
import subprocess
import sys

HARD_GATES = ("gate_drive_crosstalk", "gate_coupler_t1")
MEASURE = "gate_lines_measure"
CONTROL_LINE = HARD_GATES + (MEASURE,)
SANITIZER_LABEL = "sanitizer_disabled"
REDUCED_MEASURE = "gate_lines_measure_reduced"
REDUCED_HARD = ("gate_drive_crosstalk_reduced", "gate_coupler_t1_reduced")
REDUCED = (REDUCED_MEASURE,) + REDUCED_HARD
SLOW_LABEL = "slow"
REQUIRE_REDUCED_RUN = "--require-reduced-run"

# Kept in step with the CMake comment on the DISABLED block.
SANITIZER_REASON = (
    "Disabled under -fsanitize (label sanitizer_disabled). The full three-chip measure is "
    "about 552 s under gcc ASan and is not run in the asan/ubsan or sanitizers-nightly jobs. "
    "The hard gates read the fixture that measure writes; without that file they are a setup "
    "failure and print no GATE_VIOLATION. A reduced fixture (BF-49 and GF-97, same mesh and "
    "the same 10 % / 10x literals) is registered as gate_lines_measure_reduced, "
    "gate_drive_crosstalk_reduced and gate_coupler_t1_reduced, labelled slow, so only "
    "sanitizers-nightly runs it. Thresholds are unchanged."
)


def fail(message):
    print(f"expected_fail_summary: {message}", file=sys.stderr)
    return 1


def prop_values(test, name):
    for prop in test.get("properties") or []:
        if prop.get("name") == name:
            value = prop.get("value")
            if value is None:
                return []
            if isinstance(value, list):
                return [str(v) for v in value]
            return [str(value)]
    return []


def is_disabled(test):
    values = [v.strip().lower() for v in prop_values(test, "DISABLED")]
    if not values:
        return False
    return any(v not in ("0", "false", "off", "no", "") for v in values)


def labels_of(test):
    labels = []
    for raw in prop_values(test, "LABELS"):
        labels.extend(part for part in raw.split(";") if part)
    return labels


def load_tests(build_dir):
    proc = subprocess.run(
        ["ctest", "--show-only=json-v1"],
        cwd=build_dir,
        check=False,
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr.strip() or proc.stdout.strip() or "ctest --show-only failed")
    data = json.loads(proc.stdout)
    tests = data.get("tests")
    if not isinstance(tests, list):
        raise RuntimeError("ctest JSON has no tests list")
    return tests


def parse_last_test_log(path):
    """Map test name -> (status, output). Status is Passed/Failed/Not Run/..."""
    if not os.path.isfile(path):
        return {}
    text = open(path, encoding="utf-8", errors="replace").read()
    found = {}
    # CTest writes one block per test. The name is on "Testing: <name>" and the
    # result is a later line "Test Passed." / "Test Failed." / "Not Run".
    parts = re.split(r"(?m)^(?=\d+/\d+ Testing: )", text)
    for part in parts:
        match = re.match(r"\d+/\d+ Testing: (\S+)", part)
        if not match:
            continue
        name = match.group(1)
        output = part
        # A normal pass writes "Test Passed." A PASS_REGULAR_EXPRESSION pass writes
        # "Test Pass Reason:" and does not write "Test Passed." (CMake 3.28).
        # "Required regular expression not found" is also under "Test Pass Reason:"
        # and is not a pass. DISABLED tests still get one of these blocks with an
        # empty command; the console line is "Not Run (Disabled)". Callers that
        # already know the test is DISABLED must ignore this status.
        if re.search(r"(?m)^Test Failed\.", part) or re.search(r"(?m)^Test Fail Reason:", part):
            status = "Failed"
        elif re.search(r"Required regular expression not found", part):
            status = "Failed"
        elif re.search(r"(?m)^Test Passed\.", part) or re.search(r"(?m)^Test Pass Reason:", part):
            status = "Passed"
        elif re.search(r"(?m)^Not Run", part) or "(Disabled)" in part:
            status = "Not Run"
        elif re.search(r"(?m)^Test Timed out", part):
            status = "Timeout"
        else:
            status = "unknown"
        found[name] = (status, output)
    if found:
        return found
    # Fallback: the short summary lines, which have no captured output.
    for match in re.finditer(
        r"(?m)^\s*\d+/\d+ Test\s+#\d+: (\S+).+?\*+(Passed|Failed|\*\*Timeout|\*\*\*Not Run)",
        text,
    ):
        name, status = match.group(1), match.group(2)
        if "Passed" in status:
            status = "Passed"
        elif "Failed" in status:
            status = "Failed"
        elif "Not Run" in status:
            status = "Not Run"
        else:
            status = "Timeout"
        found.setdefault(name, (status, ""))
    return found


def interesting_lines(output):
    lines = []
    for line in output.splitlines():
        stripped = line.strip()
        if stripped.startswith("GATE_VIOLATION") or stripped.startswith("expected_fail:") or stripped.startswith("FAIL "):
            lines.append(stripped)
    return lines


def check_ran(name, hard, heading, ran, errors, sections):
    """Require CTest Passed; a hard gate also needs GATE_VIOLATION and expected_fail: lines."""
    status, output = ran.get(name, (None, ""))
    if status != "Passed":
        errors.append(f"{name} expected CTest Passed, found {status or 'no LastTest.log entry'}")
    lines = interesting_lines(output)
    if hard:
        if not any(line.startswith("GATE_VIOLATION") for line in lines):
            errors.append(f"{name} Passed without a GATE_VIOLATION line")
        if not any(line.startswith("expected_fail:") for line in lines):
            errors.append(f"{name} Passed without an expected_fail: line")
    sections.append(f"### `{name}` ({heading})")
    sections.append("")
    sections.append(f"- CTest: {status or 'not in LastTest.log'}.")
    if hard:
        sections.append("- Thresholds are **not** met. A green result is the expected failure, pending the scs-bot geometry.")
    for line in lines:
        sections.append(f"- `{line}`")
    sections.append("")


def format_report(sections):
    lines = [
        "## Expected-fail gates",
        "",
        "A CTest pass on an `expected_fail` gate means the check finished and the expected violation was recorded.",
        "It does not mean the threshold was met. The control-line hard gates stay expected-fail on `GATE_VIOLATION` until the scs-bot geometry lands.",
        "",
    ]
    lines.extend(sections)
    if sections and not sections[-1].endswith("\n"):
        pass
    text = "\n".join(lines).rstrip() + "\n"
    return text


def main(argv):
    flags = [a for a in argv[1:] if a.startswith("--")]
    positional = [a for a in argv[1:] if not a.startswith("--")]
    unknown = [f for f in flags if f != REQUIRE_REDUCED_RUN]
    if unknown or len(positional) > 1:
        return fail(f"usage: expected_fail_summary.py [{REQUIRE_REDUCED_RUN}] [build_dir]")
    require_reduced_run = REQUIRE_REDUCED_RUN in flags
    build_dir = positional[0] if positional else "."
    build_dir = os.path.abspath(build_dir)
    # Read the log first. `ctest --show-only` reinitialises Testing/Temporary/LastTest.log
    # and would wipe the run we are summarising.
    log_path = os.path.join(build_dir, "Testing", "Temporary", "LastTest.log")
    ran = parse_last_test_log(log_path)
    log_existed = os.path.isfile(log_path)
    try:
        tests = load_tests(build_dir)
    except (OSError, json.JSONDecodeError, RuntimeError) as exc:
        return fail(str(exc))

    by_name = {t.get("name"): t for t in tests}

    sections = []
    errors = []

    missing = [name for name in CONTROL_LINE if name not in by_name]
    if missing:
        errors.append("not registered: " + ", ".join(missing))

    disabled_control = []
    enabled_control = []
    for name in CONTROL_LINE:
        test = by_name.get(name)
        if test is None:
            continue
        if is_disabled(test):
            disabled_control.append(name)
            if SANITIZER_LABEL not in labels_of(test):
                errors.append(f"{name} is DISABLED but missing the {SANITIZER_LABEL} label")
        else:
            enabled_control.append(name)

    if disabled_control and enabled_control:
        errors.append(
            "control-line gates are mixed enabled/disabled: "
            + ", ".join(disabled_control)
            + " disabled; "
            + ", ".join(enabled_control)
            + " enabled"
        )

    if disabled_control and not enabled_control:
        sections.append("### Sanitizer builds")
        sections.append("")
        sections.append(SANITIZER_REASON)
        sections.append("")
        for name in disabled_control:
            labels = ", ".join(labels_of(by_name[name]))
            # CTest still writes a LastTest.log block for a DISABLED test, and that
            # block says "Test Passed." or "Test Pass Reason:" even though the test
            # did not run. The ctest summary line is "Not Run (Disabled)".
            sections.append(f"- `{name}`: not run (Disabled). Labels: {labels}.")
        sections.append("")

        # The reduced trio is the sanitizer coverage of the control-line gates. It must be
        # registered and enabled; with --require-reduced-run it must also have run.
        missing_reduced = [name for name in REDUCED if name not in by_name]
        if missing_reduced:
            errors.append("sanitizer build: reduced trio not registered: " + ", ".join(missing_reduced))
        for name in REDUCED:
            test = by_name.get(name)
            if test is None:
                continue
            if is_disabled(test):
                errors.append(f"sanitizer build: {name} is DISABLED; the reduced trio must run under -fsanitize")
            if SLOW_LABEL not in labels_of(test):
                errors.append(f"sanitizer build: {name} is missing the {SLOW_LABEL} label")
        present_reduced = [name for name in REDUCED if name in by_name and not is_disabled(by_name[name])]
        if require_reduced_run:
            if not log_existed:
                errors.append(f"{REQUIRE_REDUCED_RUN}: no {log_path}")
            for name in present_reduced:
                if name in ran:
                    continue
                errors.append(f"{REQUIRE_REDUCED_RUN}: {name} did not run (no LastTest.log entry)")
        for name in present_reduced:
            if not require_reduced_run and name not in ran:
                sections.append(
                    f"- `{name}`: not run in this job (label {SLOW_LABEL} excluded); "
                    "sanitizers-nightly runs it."
                )
                continue
            if name not in ran:
                continue  # already reported as an error above
            hard = name in REDUCED_HARD
            heading = "reduced hard gate under -fsanitize, expected_fail" if hard else "reduced fixture measure under -fsanitize"
            check_ran(name, hard, heading, ran, errors, sections)
        if present_reduced and sections[-1] != "":
            sections.append("")
    elif require_reduced_run:
        errors.append(
            f"{REQUIRE_REDUCED_RUN} needs a sanitizer build (the control-line gates DISABLED); "
            "the reduced trio is not registered otherwise"
        )

    if enabled_control:
        if not os.path.isfile(log_path):
            errors.append(f"enabled control-line gates have no {log_path}")
        for name in enabled_control:
            hard = name in HARD_GATES
            heading = "hard gate, expected_fail" if hard else "fixture measure (this entry passes)"
            check_ran(name, hard, heading, ran, errors, sections)

    # Other expected_fail tests that actually ran. Informational: do not fail the summary
    # if a partial ctest omitted them.
    reported = set(CONTROL_LINE) | set(REDUCED)
    for test in tests:
        name = test.get("name")
        if not name or name in reported:
            continue
        if "expected_fail" not in labels_of(test):
            continue
        if is_disabled(test):
            continue
        status, output = ran.get(name, (None, ""))
        if status is None:
            continue
        lines = interesting_lines(output)
        sections.append(f"### `{name}` (expected_fail)")
        sections.append("")
        sections.append(f"- CTest: {status}. A green result is the expected failure mode, not a met threshold.")
        for line in lines[:12]:
            sections.append(f"- `{line}`")
        sections.append("")

    report = format_report(sections)
    sys.stdout.write(report)
    summary_path = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary_path:
        with open(summary_path, "a", encoding="utf-8") as handle:
            handle.write(report)

    if errors:
        for message in errors:
            print(f"expected_fail_summary: {message}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
