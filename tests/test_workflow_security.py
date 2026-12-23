"""Guards for the GitHub Actions rules in docs/security.md.

These read the workflow files as text (no YAML dependency) and fail if a change would let code from a
pull request reach a privileged context or a volunteer's machine.
"""
import pathlib
import re

import pytest

WF = sorted((pathlib.Path(__file__).resolve().parents[1] / ".github" / "workflows").glob("*.y*ml"))


def _text(p):
    return p.read_text()


def _on_block(text):
    m = re.search(r"^on:(.*?)(?=^\S)", text, re.S | re.M)
    return m.group(1) if m else ""


@pytest.mark.parametrize("p", WF, ids=lambda p: p.name)
def test_no_privileged_pr_triggers(p):
    """pull_request_target / workflow_run / issue_comment run with secrets on untrusted input."""
    on = _on_block(_text(p))
    for bad in ("pull_request_target", "workflow_run", "issue_comment", "issues:"):
        assert bad not in on, f"{p.name}: '{bad}' trigger is not allowed (docs/security.md)"


@pytest.mark.parametrize("p", WF, ids=lambda p: p.name)
def test_actions_pinned_to_sha(p):
    for line in _text(p).splitlines():
        m = re.search(r"uses:\s*([^\s#]+)", line)
        if m and not m.group(1).startswith("./"):
            assert re.search(r"@[0-9a-f]{40}$", m.group(1)), f"{p.name}: pin '{m.group(1)}' to a commit SHA"


@pytest.mark.parametrize("p", WF, ids=lambda p: p.name)
def test_explicit_permissions(p):
    assert re.search(r"^permissions:", _text(p), re.M), f"{p.name}: needs a top-level permissions block"


@pytest.mark.parametrize("p", WF, ids=lambda p: p.name)
def test_no_self_hosted_on_pull_requests(p):
    """A fork PR can edit any workflow it triggers, so PR-triggered jobs must stay on GitHub's machines."""
    t = _text(p)
    if "pull_request" in _on_block(t) or re.search(r"^on:\s*\[.*pull_request", t, re.M):
        assert "self-hosted" not in t, f"{p.name}: self-hosted runners must not run pull_request workflows"


@pytest.mark.parametrize("p", WF, ids=lambda p: p.name)
def test_no_untrusted_expressions_in_scripts(p):
    """${{ }} inside run: is pasted into the shell before it runs; pass values through env: instead."""
    lines = _text(p).splitlines()
    in_run, indent = False, 0
    for i, line in enumerate(lines, 1):
        s = line.lstrip()
        ind = len(line) - len(s)
        if re.match(r"(- )?run:\s*[|>]", s):
            in_run, indent = True, ind
            continue
        if in_run and s and ind <= indent:
            in_run = False
        inline = re.match(r"(- )?run:\s*(\S.*)", s)
        if in_run or inline:
            assert "${{" not in (line if in_run else inline.group(2)), f"{p.name}:{i}: move ${{{{ }}}} into env:"


OWN_PR = ("github.event.pull_request.user.login == github.repository_owner && "
          "github.event.pull_request.head.repo.full_name == github.repository")


def _jobs(text):
    """Text of each job, split on the two-space job keys under jobs:."""
    body = text[re.search(r"^jobs:.*\n", text, re.M).end():]
    return [j for j in re.split(r"(?m)^(?=  [\w-]+:)", body) if re.match(r"  [\w-]+:", j)]


@pytest.mark.parametrize("p", WF, ids=lambda p: p.name)
def test_outside_pull_requests_never_run_their_code(p):
    """Rule 7: a pull_request job runs for Troy's own PRs only, or checks out base code for everyone else."""
    t = _text(p)
    if not re.search(r"\bpull_request\b", _on_block(t)):
        return
    guard = f"    if: ${{{{ github.event_name != 'pull_request' || ({OWN_PR}) }}}}\n"
    base = (f"ref: ${{{{ ({OWN_PR}) && github.event.pull_request.head.sha "
            "|| github.event.pull_request.base.sha }}")
    for job in _jobs(t):
        if guard in job:
            continue
        checkouts = job.count("uses: actions/checkout@")
        assert checkouts and job.count(base) == checkouts, f"{p.name}: job can run code from an outside pull request"


@pytest.mark.parametrize("p", WF, ids=lambda p: p.name)
def test_push_triggers_skip_bot_branches(p):
    """Dependabot pushes branches to this repository, so push workflows must not run on them."""
    on = _on_block(_text(p))
    if re.search(r"\bpush\b", on):
        assert re.search(r'branches: \[(main|"?claude/[^\],]*)\]|tags: \["v\*"\]|branches-ignore: \["dependabot/\*\*"\]', on), \
            f"{p.name}: push trigger must name main, claude/ branches or v* tags, or skip dependabot/**"
