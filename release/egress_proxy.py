"""Tiny allowlisting HTTPS proxy for the volunteer sandbox (release/volunteer-compose.yml).

The runner container sits on an internal Docker network with no route out. Its only way out is this
proxy, which accepts `CONNECT host:443` for the hosts below and nothing else: no plain HTTP, no other
ports, no addresses that resolve to private or local networks. The TLS stream itself passes through
untouched, so the proxy never sees or holds any data or credentials.

Standard library only, so it adds no dependency to the image.
"""
from __future__ import annotations

import asyncio
import ipaddress
import os
import socket
import sys

ALLOWED = {
    "gea.esac.esa.int",   # Gaia Archive TAP (Track A data)
    "api.github.com",     # which units are already done or claimed (file names and issue titles)
}
PORT = int(os.environ.get("PROXY_PORT", "3128"))
MAX_CONN = 32
_sem = asyncio.Semaphore(MAX_CONN)


def log(msg: str) -> None:
    print(msg, file=sys.stderr, flush=True)


async def _pipe(r: asyncio.StreamReader, w: asyncio.StreamWriter) -> None:
    try:
        while data := await r.read(65536):
            w.write(data)
            await w.drain()
    except (ConnectionError, asyncio.IncompleteReadError):
        pass
    finally:
        w.close()


def _public_addr(host: str) -> str | None:
    """Resolve host and return a public IPv4/IPv6 address, or None."""
    for *_, sa in socket.getaddrinfo(host, 443, type=socket.SOCK_STREAM):
        ip = ipaddress.ip_address(sa[0])
        if ip.is_global:
            return sa[0]
    return None


async def handle(cr: asyncio.StreamReader, cw: asyncio.StreamWriter) -> None:
    async with _sem:
        try:
            head = await asyncio.wait_for(cr.readuntil(b"\r\n\r\n"), 15)
        except (asyncio.TimeoutError, asyncio.IncompleteReadError, asyncio.LimitOverrunError, ConnectionError):
            cw.close()
            return
        line = head.split(b"\r\n", 1)[0].decode("latin-1")
        parts = line.split()
        target = parts[1] if len(parts) == 3 and parts[0] == "CONNECT" else ""
        host, _, port = target.rpartition(":")
        host = host.lower()
        if host not in ALLOWED or port != "443":
            log(f"refused: {line[:120]!r}")
            cw.write(b"HTTP/1.1 403 Forbidden\r\nContent-Length: 0\r\n\r\n")
            await cw.drain()
            cw.close()
            return
        try:
            addr = await asyncio.get_running_loop().run_in_executor(None, _public_addr, host)
            if addr is None:
                raise OSError("no public address")
            ur, uw = await asyncio.wait_for(asyncio.open_connection(addr, 443), 20)
        except (OSError, asyncio.TimeoutError) as e:
            log(f"upstream failed for {host}: {e}")
            cw.write(b"HTTP/1.1 502 Bad Gateway\r\nContent-Length: 0\r\n\r\n")
            await cw.drain()
            cw.close()
            return
        log(f"allowed: {host}")
        cw.write(b"HTTP/1.1 200 Connection Established\r\n\r\n")
        await cw.drain()
        await asyncio.gather(_pipe(cr, uw), _pipe(ur, cw))


async def main() -> None:
    server = await asyncio.start_server(handle, "0.0.0.0", PORT, limit=8192)
    log(f"egress proxy on :{PORT}, allowing {', '.join(sorted(ALLOWED))}")
    async with server:
        await server.serve_forever()


if __name__ == "__main__":
    asyncio.run(main())
