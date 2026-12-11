"""Breakthrough Listen Open Data Archive access: file index queries and coarse-channel reads.

The fine-resolution ("0000") HDF5 files are huge (one spliced Green Bank L-band scan is ~15-30 GB), but they are
stored in chunks of one coarse channel (~1M fine channels, ~2.9 MHz).  Reading over HTTP with range requests
fetches only the chunks of the band we search, so one unit downloads a few hundred MB per scan instead of the
whole file.

Requires: h5py, hdf5plugin (bitshuffle), fsspec, aiohttp (see requirements-radio.txt).
The archive API is HTTP only.
"""
from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request

import numpy as np

API = "http://seti.berkeley.edu/opendata/api/query-files"
GBT_COARSE_HZ = 187.5e6 / 64


def api_query(params: dict, retries: int = 3, timeout: int = 120):  # noqa: D103
    url = f"{API}?{urllib.parse.urlencode(params)}"
    for i in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as r:
                txt = r.read().decode()
            try:
                return json.loads(txt)
            except json.JSONDecodeError:              # older API versions answered with single quotes
                return json.loads(txt.replace("'", '"'))
        except Exception:
            if i == retries - 1:
                raise
            time.sleep(5 * (i + 1))


def get_json(url: str, retries: int = 3, timeout: int = 120):
    for i in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as r:
                txt = r.read().decode()
            try:
                return json.loads(txt)
            except json.JSONDecodeError:
                return json.loads(txt.replace("'", '"'))
        except Exception:
            if i == retries - 1:
                raise
            time.sleep(5 * (i + 1))


class Scan:
    """One fine-resolution HDF5 scan, local path or http(s) URL, opened lazily."""

    def __init__(self, path: str):
        self.path = path
        self._raw = None
        self._h5 = None
        self.net = {"bytes": 0, "requests": 0}

    def __enter__(self):
        import h5py
        import hdf5plugin  # noqa: F401  (registers the bitshuffle filter)

        if self.path.startswith(("http://", "https://")):
            import aiohttp
            import fsspec

            timeout = aiohttp.ClientTimeout(total=None, sock_connect=60, sock_read=300)
            self._raw = fsspec.open(self.path, "rb", block_size=1 << 19, cache_type="bytes",
                                    client_kwargs={"timeout": timeout}).open()
            fetch = getattr(getattr(self._raw, "cache", None), "fetcher", None)
            if fetch is not None:
                def counting(start, end):
                    b = fetch(start, end)
                    self.net["bytes"] += len(b)
                    self.net["requests"] += 1
                    return b
                self._raw.cache.fetcher = counting
            self._h5 = h5py.File(self._raw, "r")
        else:
            self._h5 = h5py.File(self.path, "r")
        d = self._h5["data"]
        a = {k: (v.decode() if isinstance(v, bytes) else v) for k, v in d.attrs.items()}
        self.shape = d.shape                                      # (nt, nifs, nchans)
        self.chunks = d.chunks
        self.fch1 = float(a["fch1"]) * 1e6                        # Hz
        self.foff = float(a["foff"]) * 1e6                        # Hz (negative at Green Bank)
        self.tsamp = float(a["tsamp"])
        self.tstart = float(a["tstart"])                          # MJD
        self.source = str(a.get("source_name", ""))
        self.nchans = int(self.shape[2])
        nfpc = a.get("nfpc")
        guess = round(GBT_COARSE_HZ / abs(self.foff))           # Green Bank: 187.5 MHz / 64 coarse channels
        if nfpc:
            self.nfpc = int(nfpc)
        elif guess > 0 and self.nchans % guess == 0:
            self.nfpc = int(guess)
        else:
            self.nfpc = int(self.chunks[2]) if self.chunks else self.nchans
        self.attrs = {k: (v if isinstance(v, (int, float, str)) else str(v)) for k, v in a.items()}
        return self

    def __exit__(self, *exc):
        try:
            self._h5.close()
        finally:
            if self._raw is not None:
                self._raw.close()

    @property
    def n_coarse(self) -> int:
        return self.nchans // self.nfpc

    def coarse_range_hz(self, k: int):
        f_a = self.fch1 + k * self.nfpc * self.foff
        f_b = self.fch1 + (k + 1) * self.nfpc * self.foff
        return min(f_a, f_b), max(f_a, f_b)

    def coarse_channels_in(self, fmin_hz: float, fmax_hz: float):
        out = []
        for k in range(self.n_coarse):
            lo, hi = self.coarse_range_hz(k)
            if hi > fmin_hz and lo < fmax_hz:
                out.append(k)
        return out

    def read_coarse(self, k: int):
        """(data (nt, nfpc) float32, f0_hz of its first channel)."""
        a = k * self.nfpc
        x = self._h5["data"][:, 0, a: a + self.nfpc].astype(np.float32)
        return x, self.fch1 + a * self.foff
