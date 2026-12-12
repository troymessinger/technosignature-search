# Volunteer release image (docs/volunteer.md, docs/security.md rule 3).
# Built only by .github/workflows/release.yml from a v* tag on main, then signed and attested.
# It contains the reviewed pipeline code and the Track A unit list, nothing else: no tests, no results,
# no .git, no CLAUDE.md or .claude/, no credentials.

# python:3.12-slim, pinned by digest so a release can be rebuilt from the same base.
FROM python@sha256:5b5fe805d367f8f5a359ded6ab2652b7f9a206453ee6ee789c0045ba6ec15016

ARG TS_GIT_COMMIT=unknown
ENV TS_GIT_COMMIT=${TS_GIT_COMMIT} \
    PYTHONPATH=/app PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 PYTHONSAFEPATH=1 \
    PIP_NO_CACHE_DIR=1 PIP_DISABLE_PIP_VERSION_CHECK=1 \
    HOME=/tmp XDG_CACHE_HOME=/tmp/.cache MPLCONFIGDIR=/tmp/.mpl

# Exact versions with hashes: pip refuses any file that does not match the lock.
COPY release/requirements.lock /tmp/requirements.lock
RUN pip install --no-deps --require-hashes --only-binary=:all: -r /tmp/requirements.lock \
 && rm /tmp/requirements.lock \
 && pip uninstall -y pip

WORKDIR /app
COPY LICENSE /app/LICENSE
COPY work_units/track_a_units.csv /app/work_units/track_a_units.csv
COPY pipeline /app/pipeline
COPY release/egress_proxy.py /app/release/egress_proxy.py
# Code is owned by root and not writable; the image runs as "nobody".
RUN python -m compileall -q /app/pipeline /app/release && chmod -R a-w /app && mkdir /out && chown 65534:65534 /out

USER 65534:65534
ENTRYPOINT ["python", "-m", "pipeline.volunteer"]
CMD ["--help"]

LABEL org.opencontainers.image.source="https://github.com/troymessinger/technosignature-search" \
      org.opencontainers.image.description="Volunteer runner for technosignature-search Track A units" \
      org.opencontainers.image.licenses="MIT"
