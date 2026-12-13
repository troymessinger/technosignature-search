"""Guards for the volunteer release image (docs/volunteer.md, docs/security.md rules 3 and 4)."""
import asyncio
import pathlib
import re

import pytest

from pipeline import volunteer
from release import egress_proxy

ROOT = pathlib.Path(__file__).resolve().parents[1]


def test_release_runs_only_for_tags_and_checks_main():
    t = (ROOT / ".github/workflows/release.yml").read_text()
    on = re.search(r"^on:(.*?)(?=^\S)", t, re.S | re.M).group(1)
    assert "tags:" in on and "pull_request" not in on and "branches" not in on
    assert "merge-base --is-ancestor" in t, "release must refuse tags that are not on main"
    assert "cosign sign" in t and "attest-build-provenance" in t


def test_dockerfile_is_unprivileged_and_minimal():
    t = (ROOT / "release/Dockerfile").read_text()
    assert re.search(r"^FROM \S+@sha256:[0-9a-f]{64}$", t, re.M), "pin the base image by digest"
    assert re.search(r"^USER 65534:65534$", t, re.M)
    assert "--require-hashes" in t
    copies = re.findall(r"^COPY (\S+)", t, re.M)
    for c in copies:
        assert not c.startswith((".", "results", "tests", "CLAUDE")), f"{c} must not go into the image"


def test_lockfile_pins_everything_with_hashes():
    lines = (ROOT / "release/requirements.lock").read_text().splitlines()
    pkgs = [l for l in lines if re.match(r"^[a-z0-9]", l, re.I)]
    assert pkgs and all("==" in p for p in pkgs)
    assert sum("--hash=sha256:" in l for l in lines) >= len(pkgs)


@pytest.mark.parametrize("bad", ["A-0768", "B-0001", "A-12", "A-0001;rm", "../A-0001", ""])
def test_unit_ids_are_checked(bad):
    with pytest.raises(SystemExit):
        volunteer.check_unit(bad)


def test_done_list_only_accepts_unit_file_names(monkeypatch):
    class R:
        def raise_for_status(self): pass
        def json(self):
            return [{"name": "A-0001.json"}, {"name": "A-0002.csv"}, {"name": "$(evil).json"}, "x", {"name": "A-9999x.json"}]
    monkeypatch.setattr(volunteer.requests, "get", lambda *a, **k: R())
    assert volunteer.done_on_main() == {"A-0001"}


def test_units_come_from_the_shipped_list():
    u = volunteer.all_units()
    assert len(u) == 768 and u[0] == "A-0000" and u[-1] == "A-0767"


async def _ask(port, request):
    r, w = await asyncio.open_connection("127.0.0.1", port)
    w.write(request)
    await w.drain()
    line = await r.readline()
    w.close()
    return line


@pytest.mark.parametrize("req", [
    b"CONNECT example.com:443 HTTP/1.1\r\n\r\n",
    b"CONNECT gea.esac.esa.int:80 HTTP/1.1\r\n\r\n",
    b"CONNECT gea.esac.esa.int.evil.com:443 HTTP/1.1\r\n\r\n",
    b"GET http://gea.esac.esa.int/ HTTP/1.1\r\n\r\n",
])
def test_egress_proxy_refuses_anything_else(req):
    async def run():
        server = await asyncio.start_server(egress_proxy.handle, "127.0.0.1", 0)
        port = server.sockets[0].getsockname()[1]
        try:
            return await _ask(port, req)
        finally:
            server.close()
    assert asyncio.run(run()).startswith(b"HTTP/1.1 403")


def test_egress_proxy_refuses_private_addresses(monkeypatch):
    monkeypatch.setattr(egress_proxy.socket, "getaddrinfo", lambda *a, **k: [(0, 0, 0, "", ("10.0.0.5", 443))])
    assert egress_proxy._public_addr("gea.esac.esa.int") is None
