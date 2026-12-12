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
