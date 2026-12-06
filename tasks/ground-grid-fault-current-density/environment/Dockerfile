FROM python:3.11-slim

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

RUN pip install --no-cache-dir \
    numpy==1.26.4 \
    scipy==1.13.1

RUN mkdir -p /root/data /root/results
COPY data/ground_grid_records.json /root/data/ground_grid_records.json
RUN chmod 0444 /root/data/ground_grid_records.json && \
    chmod 0555 /root/data

WORKDIR /root
