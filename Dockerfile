FROM --platform=linux/amd64 python:3.11-slim
RUN pip install --no-cache-dir pandas==2.2.3 pyarrow==18.1.0 \
 && apt-get update && apt-get install -y --no-install-recommends procps \
 && rm -rf /var/lib/apt/lists/*
COPY bin/ /usr/local/bin/
RUN chmod +x /usr/local/bin/*.py
