# Volunteer quickstart: run the signed release on your own computer

> **Parked.** For now the project takes contributions only through volunteers' own AI agents; see
> [CONTINUE.md](../CONTINUE.md). This container route is kept for later and is not offered yet.

You can lend your computer to the search by running the project's **release image**: a container
that holds only code the maintainer reviewed and released. It never runs code from pull requests,
forks, branches, issues or comments, it has no access to your files apart from one `out` folder, and
it gets no passwords or tokens. What it produces is data (`A-NNNN.json` files) that GitHub Actions
re-runs and checks before anything is accepted. The design is in [security.md](security.md).

Each sky unit takes a few minutes and a few hundred MB of memory, and downloads one table from the
Gaia Archive (ESA).

## What you need (once)

| | Windows 10/11 | macOS | Linux |
|---|---|---|---|
| Container engine | [Docker Desktop](https://docs.docker.com/desktop/setup/install/windows-install/) (WSL 2 backend) | [Docker Desktop](https://docs.docker.com/desktop/setup/install/mac-install/) | Docker Engine (`sudo apt install docker.io docker-compose-v2` or your distribution's packages) |
| Signature check, either | `winget install --id GitHub.cli`, then `gh auth login` | `brew install gh`, then `gh auth login` | [GitHub CLI](https://github.com/cli/cli#installation), then `gh auth login` |
| ... or | [cosign](https://docs.sigstore.dev/cosign/system_config/installation/) | `brew install cosign` | [cosign](https://docs.sigstore.dev/cosign/system_config/installation/) |

A free GitHub account is enough for `gh`. You do not need Python, git or a copy of the repository.

## 1. Verify the release

Pick the newest release (the version below is an example; the
[package page](https://github.com/troymessinger/technosignature-search/pkgs/container/technosignature-search)
lists them). Pull it, note its digest, and check that digest was built and signed by this
repository's release workflow from a release tag. Always run the image **by digest**, so what you
run is exactly what you checked.

**macOS and Linux** (Terminal):

```bash
V=v0.2.0
docker pull ghcr.io/troymessinger/technosignature-search:$V
IMG=$(docker inspect --format '{{index .RepoDigests 0}}' ghcr.io/troymessinger/technosignature-search:$V)
echo "$IMG"
gh attestation verify "oci://$IMG" --repo troymessinger/technosignature-search \
  --signer-workflow troymessinger/technosignature-search/.github/workflows/release.yml
```

**Windows** (PowerShell):

```powershell
$V = "v0.2.0"
docker pull ghcr.io/troymessinger/technosignature-search:$V
$IMG = docker inspect --format '{{index .RepoDigests 0}}' ghcr.io/troymessinger/technosignature-search:$V
$IMG
gh attestation verify "oci://$IMG" --repo troymessinger/technosignature-search `
  --signer-workflow troymessinger/technosignature-search/.github/workflows/release.yml
```

It must end with `Verification succeeded!`. If it fails, do not run the image; please open an issue.

**Using cosign instead of gh** (same on every system; in PowerShell use `$IMG` and backticks):

```bash
cosign verify "$IMG" \
  --certificate-oidc-issuer https://token.actions.githubusercontent.com \
  --certificate-identity "https://github.com/troymessinger/technosignature-search/.github/workflows/release.yml@refs/tags/$V"
```

## 2. Run it

### Recommended: network limited to the archive

This uses a small file, [`release/volunteer-compose.yml`](../release/volunteer-compose.yml), that
puts the runner on a Docker network with no way out except a tiny proxy (from the same signed image)
that allows HTTPS only to `gea.esac.esa.int` (the Gaia Archive) and `api.github.com` (to see which
units are already done). Download it from the release tag, read it (it is short), and keep it in an
empty folder.

**macOS:**

```bash
mkdir -p ~/ts-volunteer/out && cd ~/ts-volunteer
curl -fsSLO "https://raw.githubusercontent.com/troymessinger/technosignature-search/$V/release/volunteer-compose.yml"
TS_IMAGE="$IMG" docker compose -f volunteer-compose.yml run --rm runner --next 3 --contributor <your-github-handle>
docker compose -f volunteer-compose.yml down
```

**Linux** (same, but the container writes as your own user id):

```bash
mkdir -p ~/ts-volunteer/out && cd ~/ts-volunteer
curl -fsSLO "https://raw.githubusercontent.com/troymessinger/technosignature-search/$V/release/volunteer-compose.yml"
TS_IMAGE="$IMG" TS_UID=$(id -u) TS_GID=$(id -g) \
  docker compose -f volunteer-compose.yml run --rm runner --next 3 --contributor <your-github-handle>
docker compose -f volunteer-compose.yml down
```

**Windows** (PowerShell):

```powershell
New-Item -ItemType Directory -Force "$HOME\ts-volunteer\out" | Out-Null; Set-Location "$HOME\ts-volunteer"
Invoke-WebRequest "https://raw.githubusercontent.com/troymessinger/technosignature-search/$V/release/volunteer-compose.yml" -OutFile volunteer-compose.yml
$env:TS_IMAGE = $IMG
docker compose -f volunteer-compose.yml run --rm runner --next 3 --contributor <your-github-handle>
docker compose -f volunteer-compose.yml down
```

### Simpler: one command (normal Docker network)

Same sandbox, without the network limit.

```bash
# macOS / Linux
mkdir -p out
docker run --rm --read-only --tmpfs /tmp:rw,size=2g --cap-drop ALL --security-opt no-new-privileges \
  --user "$( [ "$(uname)" = Linux ] && echo "$(id -u):$(id -g)" || echo 65534:65534 )" \
  --pids-limit 256 --memory 4g --cpus 2 -v "$PWD/out:/out" \
  "$IMG" --next 3 --contributor <your-github-handle>
```

```powershell
# Windows PowerShell
New-Item -ItemType Directory -Force out | Out-Null
docker run --rm --read-only --tmpfs /tmp:rw,size=2g --cap-drop ALL --security-opt no-new-privileges `
  --user 65534:65534 --pids-limit 256 --memory 4g --cpus 2 -v "${PWD}\out:/out" `
  $IMG --next 3 --contributor <your-github-handle>
```

What the flags do: `--read-only` (the code cannot be changed), `--cap-drop ALL` and
`no-new-privileges` (no special rights inside the container), `--user` (not root), limits on
processes, memory and CPU, and one writable folder, `out`. Do not add `--privileged`, `-v` for other
folders, or `-e` with any token.

Other options: `--units A-0123,A-0124` runs specific units; `--no-injection` is faster but skips the
sensitivity check; `--self-test` checks the image offline; `--version` prints the release and commit.

## 3. Send the results

`out/` now holds one `A-NNNN.json` per unit, and nothing else. Send them as a pull request:

1. On GitHub, fork `troymessinger/technosignature-search` (or use your existing fork, synced with main).
2. Add the files to `results/units/` in your fork: drag them in with **Add file → Upload files**, or
   copy them into a clone and push.
3. Open a pull request with only those files. `verify-results` re-runs every unit on GitHub's machines
   with the project's own pipeline; it is merged only if the results match.

The runner picks free units at random, so two volunteers rarely pick the same one. To reserve units
first, open an issue titled `claim: A-0123` and run with `--units A-0123`.

## Good to know

- Nothing found is a detection. A candidate is almost always ordinary astrophysics; see
  [cautions.md](cautions.md).
- To stop at any time, press Ctrl+C. To remove everything afterwards:
  `docker image rm ghcr.io/troymessinger/technosignature-search:$V` and delete the folder.
- Only the release image is safe to run this way. Never build or run an image from a branch, fork or
  pull request, and never run one somebody sends you that fails the check in step 1.
