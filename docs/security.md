# Security: how volunteers can donate compute safely

> **Contributions are closed (since 2026-12-23).** Pull requests are limited to collaborators, so the
> volunteer routes below are not on offer. They are kept as the design to follow if that ever changes.
> The rules, above all rule 7, still apply.

Crowd computing has one core risk: someone gets code into the project, and that code then runs on
other people's machines. This page says how technosignature-search avoids that, what is already
enforced, and what is still to build. It follows the model BOINC volunteers have relied on for two
decades: **volunteers only ever run code the project itself reviewed and released, and everything that
comes back is data that gets checked.**

## Threat model

| Who | Could try to | Stopped by |
|---|---|---|
| Anyone with a GitHub account | Open a PR that changes code, workflows or `CLAUDE.md`/`.claude/` and hope it runs somewhere | Outside code is never run or merged (rule 7); fork PRs never run on volunteer machines; GitHub-hosted PR jobs get a read-only token and no secrets; volunteers run releases, not branches |
| A volunteer | Submit fake or edited results | Every submitted unit is re-run by GitHub Actions with the maintainer's pipeline (`verify-results`) and compared; a sample of merged units is re-run again later |
| A volunteer's Claude Code agent | Write code, or be steered by text it reads (prompt injection) | Donated agents may only produce data PRs; code they propose is never run or merged (rule 7); agents run under a restrictive permission file |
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
7. **Code from anyone other than Troy or Troy's own Claude is never run or merged**, on Troy's PC, in
   Claude's cloud sessions or on GitHub. Outside code may be read. A good idea is written again from
   scratch in Troy's own PR. Outside PRs that contain only Track A result files are data: they are
   checked with this repository's code. `tests`, `image-check` and `transit-smoke` skip every PR that is
   not Troy's own; push workflows skip Dependabot's branches, so its updates are read, not test-run,
   before Troy merges them.
   **These checks live in files that a fork PR can edit in its own copy**, so they stop accidents, not
   an attacker. The guarantee comes from repository settings 1 and 2 below, and from never pressing
   "Approve and run" on a PR that changes anything except `results/units/A-*.json`.

`tests/test_workflow_security.py` enforces rules 6 and 7, SHA pinning, explicit token permissions, and "no
self-hosted runners on pull-request workflows" on every push.

## Contributing compute: three ways, safest first

### A. GitHub's machines (no setup, safest)

Most work already runs on GitHub-hosted runners, free for public repositories. Nothing touches a
volunteer's computer.

### B. Your own computer, in a container (signed release image)

*Parked: not offered to volunteers yet; contributions currently come only through their own AI agents.*

Run a released image, not the repository. Step-by-step commands for Windows, macOS and Linux are in
[volunteer.md](volunteer.md). In short:

- `.github/workflows/release.yml` runs only for a `vX.Y.Z` tag on a commit already on `main` whose
  `pipeline.__version__` matches. It runs the tests, builds `release/Dockerfile` (base image pinned by
  digest, Python packages pinned with hashes in `release/requirements.lock`), checks the image with
  `release/test_image.sh`, pushes it to `ghcr.io/troymessinger/technosignature-search`, signs it with
  Sigstore keyless signing (cosign) and adds a SLSA build-provenance attestation.
- Volunteers check the signature with `gh attestation verify` or `cosign verify`, then run the image
  **by digest**.
- The image holds the pipeline and the unit list only (no tests, results, `.git`, `CLAUDE.md` or
  `.claude/`), runs as user 65534, and has no `pip`. Its entry point, `pipeline.volunteer`, uses the
  network only for the Gaia Archive query and to read which units are done; those names can only
  remove units from the list shipped in the image. It writes only `A-NNNN.json` files to `/out`.
- The recommended run (`release/volunteer-compose.yml`) puts the runner on an internal Docker network
  whose only exit is `release/egress_proxy.py`, which allows HTTPS to `gea.esac.esa.int` and
  `api.github.com` and nothing else. Both containers run read-only, unprivileged, with all
  capabilities dropped and no secrets.
- `image-check.yml` builds and checks the image on every pull request that touches the pipeline or
  the release files, without publishing anything.

The volunteer then submits `out/*.json` as a results PR, and `verify-results` re-runs them.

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
  pipeline needs a fix, it opens an issue that describes the problem. Code in an outside PR is never
  run or merged (rule 7).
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
| Release workflow: signed container image on GHCR + SLSA provenance attestation | Done (`release.yml`, [volunteer.md](volunteer.md)) |
| Weekly re-run of a 5% sample of merged units | To build |
| Repository settings below | Troy to change |

## Repository settings only the owner can change

1. **Settings → General → Features → Pull requests:** limit who can open pull requests to
   collaborators. Nobody outside can then open a PR, so no outside PR can start a workflow. This also
   stops volunteers' result PRs; while it is left open to everyone, setting 2 is the only gate.
2. **Settings → Actions → General → Fork pull request workflows:** "Require approval for all external
   contributors", and approve only PRs that change nothing except
   `results/units/A-*.json` (rule 7).
3. **Settings → Actions → General → Workflow permissions:** "Read repository contents and packages
   permissions" and untick "Allow GitHub Actions to create and approve pull requests". Every workflow
   already asks for what it needs.
4. **Settings → Actions → General → Actions permissions:** "Allow troymessinger, and select non-troymessinger,
   actions" with "Allow actions created by GitHub", and tick "Require actions to be pinned to a
   full-length commit SHA" if offered.
5. **Settings → Rules → Rulesets → New tag ruleset** for `v*`: restrict creation, update and deletion,
   so only Troy can cut a release.
6. **Settings → Rules → "main rules":** set the target to the default branch (on 2026-12-23 the ruleset
   was active but named no branch, so it protected nothing). Keep blocking force pushes and
   deletion. Requiring PRs on `main` would stop the search workflows that commit results, so leave that off; releases (rule 3)
   are the trust boundary instead.
7. **After the first release:** on the package page
   (github.com/users/troymessinger/packages/container/technosignature-search/settings) set visibility
   to **Public** so volunteers can pull it, and check that only this repository has write access.
8. **Settings → Code security:** turn on Dependabot alerts and security updates, and Private
   vulnerability reporting.
