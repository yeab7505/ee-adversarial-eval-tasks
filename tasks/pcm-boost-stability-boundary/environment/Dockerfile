FROM python:3.11.10-slim-bookworm

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && \
    apt-get install -y --no-install-recommends procps && \
    rm -rf /var/lib/apt/lists/*

# Pinned numerical stack; the evaluation environment runs with these exact versions.
RUN pip install --no-cache-dir numpy==1.26.4 scipy==1.13.1

WORKDIR /root
COPY data /root/data
RUN mkdir -p /root/solver
