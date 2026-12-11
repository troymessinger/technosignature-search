"""Minimal asynchronous TAP client (IRSA) with an optional table upload."""
from __future__ import annotations

import io
import time

import pandas as pd
import requests

IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP"


def _votable_bytes(df: pd.DataFrame) -> bytes:
    from astropy.table import Table
    buf = io.BytesIO()
    Table.from_pandas(df).write(buf, format="votable")
    return buf.getvalue()


def query(adql: str, upload: pd.DataFrame | None = None, url: str = IRSA_TAP, timeout_s: int = 3000) -> pd.DataFrame:
    data = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql, "PHASE": "RUN",
            "MAXREC": 5000000}
    files = None
    if upload is not None:
        data["UPLOAD"] = "t,param:t"
        files = {"t": ("t.xml", _votable_bytes(upload), "application/x-votable+xml")}
    for attempt in range(3):
        try:
            r = requests.post(f"{url}/async", data=data, files=files, timeout=300, allow_redirects=False)
            job = r.headers.get("Location")
            if r.status_code not in (200, 303) or not job:
                raise RuntimeError(f"submit failed: HTTP {r.status_code}: {r.text[-500:]}")
            t0 = time.time()
            while True:
                phase = requests.get(f"{job}/phase", timeout=60).text.strip()
                if phase == "COMPLETED":
                    break
                if phase in ("ERROR", "ABORTED"):
                    err = requests.get(f"{job}/error", timeout=60).text
                    raise ValueError(f"TAP job {phase}: {err[-800:]}")  # query errors are not retried
                if time.time() - t0 > timeout_s:
                    raise RuntimeError("TAP job timed out")
                time.sleep(5 if time.time() - t0 < 60 else 20)
            res = requests.get(f"{job}/results/result", timeout=600)
            if res.text.lstrip().startswith("<"):
                raise RuntimeError(f"unexpected result: {res.text[-500:]}")
            return pd.read_csv(io.StringIO(res.text), dtype={"ph_qual": str, "cc_flags": str, "var_flg": str,
                                                              "designation": str})
        except (requests.RequestException, RuntimeError) as e:
            if attempt == 2:
                raise
            print(f"TAP retry after: {e}")
            time.sleep(60 * (attempt + 1))
