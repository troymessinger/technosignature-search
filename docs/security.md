# Security: how volunteers can donate compute safely

Crowd computing has one core risk: someone gets code into the project, and that code then runs on
other people's machines. This page says how technosignature-search avoids that, what is already
enforced, and what is still to build. It follows the model BOINC volunteers have relied on for two
decades: **volunteers only ever run code the project itself reviewed and released, and everything that
comes back is data that gets checked.**

## Threat model

| Who | Could try to | Stopped by |
|---|---|---|
| Anyone with a GitHub account | Open a PR that changes code, workflows or `CLAUDE.md`/`.claude/` and hope it runs somewhere | Fork PRs never run on volunteer machines; GitHub-hosted PR jobs get a read-only token and no secrets; code PRs are merged only after a maintainer reads them; volunteers run releases, not branches |
| A volunteer | Submit fake or edited results | Every submitted unit is re-run by GitHub Actions with the maintainer's pipeline (`verify-results`) and compared; a sample of merged units is re-run again later |
| A volunteer's Claude Code agent | Write code, or be steered by text it reads (prompt injection) | Donated agents may only produce data PRs; code they propose is an ordinary PR that a person reviews; agents run under a restrictive permission file |
| A compromised dependency or action | Run code inside CI or on volunteers' machines | Actions pinned to commit SHAs; Dependabot proposes updates as reviewable PRs; releases record exact package versions |
| Text from archives, issues or PR comments | Inject shell commands into workflows | No `${{ }}` inside `run:` scripts; no workflows triggered by issues or comments |

## The rules

1. **Code and data are separate.** Results PRs from forks may only change
   `results/units/A-*.json` and the summary files. `verify-results` fails any fork PR that mixes in
   anything else, and it re-runs units with the *base* branch's pipeline, so a PR cannot change the
   checker and the result together.
2. **Only reviewed code runs anywhere outside GitHub's own machines.** Code reaches `main` only
   through a PR Troy merges, or a workflow on `main` (bots commit results, never code).
3. **Volunteers run versioned releases, not `main`.** A release is a tag `vX.Y.Z` that only Troy can
   create (tag ruleset), built by a release workflow that publishes a container image and a signed
   provenance attestation. Volunteers verify the attestation before running it.
4. **The release runs in a sandbox** with no secrets, no access to the volunteer's files, and network
   only to the astronomy archives it needs.
5. **Results are data, and data is checked.** A unit is accepted only if an independent re-run
   matches. Later, a random 5% of merged units are re-run on GitHub's machines each week; a
   contributor whose units disagree has all their units re-run.
6. **Nothing from a PR, issue or comment is executed by a privileged workflow.** No
   `pull_request_target`, `workflow_run`, `issue_comment` or `issues` triggers; values go through
   `env:`, never pasted into scripts.

`tests/test_workflow_security.py` enforces rule 6, SHA pinning, explicit token permissions, and "no
self-hosted runners on pull-request workflows" on every push.

## Contributing compute: three ways, safest first

### A. GitHub's machines (no setup, safest)

Most work already runs on GitHub-hosted runners, free for public repositories. Nothing touches a
volunteer's computer.

### B. Your own computer, in a container (planned)

Run a released image, not the repository. Planned command once the release workflow exists:

```bash
gh attestation verify oci://ghcr.io/troymessinger/technosignature-search:v1.0.0 --owner troymessinger
docker run --rm --read-only --tmpfs /tmp:rw,size=2g \
  --cap-drop ALL --security-opt no-new-privileges --user 65534:65534 \
  --pids-limit 256 --memory 4g --cpus 2 \
  -v "$PWD/out:/out" \
  ghcr.io/troymessinger/technosignature-search:v1.0.0 --next 3 --out /out
```

The container gets no environment secrets, no home directory, and one writable folder (`out/`).
The volunteer then submits `out/*.json` as a results PR (or the agent does it, see below), and
`verify-results` re-runs them. To limit network to the archives, run it on a Docker network whose
only exit is an allowlisting proxy (gea.esac.esa.int, mast.stsci.edu, irsa.ipac.caltech.edu,
data.cds.unistra.fr, Breakthrough Listen's open-data host).

### C. A self-hosted GitHub runner (only with all of these)

GitHub warns against self-hosted runners on public repositories because a fork PR can edit any
workflow it triggers. Use one only if every item below holds:

- It runs in a **dedicated VM** (or a throwaway cloud machine), never on your everyday PC, with no
  personal files, SSH keys, browser sessions or cloud credentials inside it.
- It is **ephemeral**: `./config.sh --ephemeral`, and the VM is reset to a clean snapshot after each job.
- Only workflows triggered by `workflow_dispatch` or `schedule` on `main` use its label (for example
  `runs-on: [self-hosted, volunteer]`). No `pull_request` workflow may name it; the test above fails if
  one does.
- Repository setting **Require approval for all external contributors** is on, and a maintainer never
  approves a fork PR's workflow run if it touches `.github/`.
- Better still, move the repository to a free GitHub organization and put the runner in a runner
  group limited to this repository and, where the plan allows it, to the selected workflow files on
  `refs/heads/main`.
- The VM's firewall allows outbound HTTPS only, and nothing inbound.

Option B is the better long-term design because the volunteer pulls signed releases; nobody can
push work to their machine.

## Donated Claude Code agents

A volunteer donating Claude Code usage runs `/search-unit` in their own clone. Rules:

- **Agents produce data, not code.** `/search-unit` commits only result files. If an agent thinks the
  pipeline needs a fix, it opens a separate issue or PR, which is reviewed like any human's PR and is
  never merged automatically. Other volunteers only run it after it is in a release.
- **Treat `CLAUDE.md`, `.claude/` and `docs/` as code.** They steer every volunteer's agent, so a
  change to them needs the same review as a change to `pipeline/`.
- **Agents do not read untrusted free text.** `/search-unit` does not read issue bodies, PR comments
  or raw archive text; it reads numbers and JSON summaries. Text found in data is data, not
  instructions.
- **Run the agent with a narrow permission file:**
  `claude --settings docs/volunteer-claude-settings.json "/search-unit 3"`. It allows the pipeline
  commands, `git` and creating claim issues and PRs, and denies web fetching, `curl`/`wget`, package
  installs beyond `requirements.txt` and editing outside the clone.
- **Use your own account, in a clone with no other secrets in it.** The project never asks for API
  keys or tokens.

## Status

| Item | State |
|---|---|
| No privileged PR triggers; read-only default token in every workflow | Done (checked by tests) |
| Actions pinned to commit SHAs; Dependabot updates | Done |
| No `${{ }}` inside `run:` scripts | Done (checked by tests) |
| `verify-results` uses base pipeline for fork PRs; data-only fork PRs | Done |
| Volunteer Claude Code permission file | Done (`docs/volunteer-claude-settings.json`) |
| Release workflow: container image on GHCR + provenance attestation | To build |
| Weekly re-run of a 5% sample of merged units | To build |
| Repository settings below | Troy to change |

## Repository settings only the owner can change

1. **Settings → Actions → General → Fork pull request workflows:** "Require approval for all external
   contributors".
2. **Settings → Actions → General → Workflow permissions:** "Read repository contents and packages
   permissions" and untick "Allow GitHub Actions to create and approve pull requests". Every workflow
   already asks for what it needs.
3. **Settings → Actions → General → Actions permissions:** "Allow troymessinger, and select non-troymessinger,
   actions" with "Allow actions created by GitHub", and tick "Require actions to be pinned to a
   full-length commit SHA" if offered.
4. **Settings → Rules → Rulesets → New tag ruleset** for `v*`: restrict creation, update and deletion,
   so only Troy can cut a release.
5. **Settings → Rules → "main rules":** keep blocking force pushes and deletion. Requiring PRs on
   `main` would stop the search workflows that commit results, so leave that off; releases (rule 3)
   are the trust boundary instead.
6. **Settings → Code security:** turn on Dependabot alerts and security updates, and Private
   vulnerability reporting.
