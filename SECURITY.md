# Security policy

## Supported versions

qpuforge is version 0.4.0 (`project(qpuforge VERSION 0.4.0)` in `CMakeLists.txt`). Security fixes go to the latest commit on the default branch, `main`. Release tags (for example `v0.3.0`), older commits, other branches, and forks are not supported versions.

## Reporting a vulnerability

Report a vulnerability privately with [GitHub private vulnerability reporting](https://github.com/FluffyHorizon1/qpuforge/security/advisories/new): on the repository's **Security** tab, choose **Report a vulnerability**. The report goes to the maintainers as a private security advisory.

Include the affected commit, the component (a header under `include/`, `src/`, or a script under `tools/`), and enough detail to reproduce the issue. Do not file a public issue or pull request for a suspected vulnerability. If the advisory page is not available yet, still do not disclose the report in public; private vulnerability reporting is turned on in the repository settings, separately from this file.

## Scope

In scope: the qpuforge command-line program and headers, the Python tools under `tools/`, and the CI workflows under `.github/`. Out of scope: physical-device results and design recommendations, which are modelling outputs and not security-relevant, and vulnerabilities in third-party software qpuforge only invokes (report those upstream).

## Response time

We aim to acknowledge a report within 7 days, and to send a triage decision within 7 days of that acknowledgement: a planned fix, or a dismissal with a reason. High and critical code-scanning alerts are triaged within 7 days on the same terms.
