FROM python:3.11.10-slim-bookworm

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && \
    apt-get install -y --no-install-recommends bash procps && \
    rm -rf /var/lib/apt/lists/*

# Test tooling (benchmark-wide pins) plus the same numerical stack as the agent image.
RUN pip install --no-cache-dir pytest==8.4.1 pytest-json-ctrf==0.3.5 numpy==1.26.4 scipy==1.13.1

# Unprivileged user that runs the submission.
RUN useradd --no-create-home --shell /usr/sbin/nologin runner

# Parent directories of declared artifacts and of the reward output.
RUN mkdir -p /root/solver /logs/verifier

COPY . /tests/
RUN chmod -R go-rwx /tests && chmod 700 /logs/verifier
