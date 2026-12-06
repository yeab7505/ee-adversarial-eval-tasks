FROM python:3.11-slim

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

# The submitted program runs under the system interpreter /usr/local/bin/python3.11, whose
# site-packages must hold only the allowed packages (NumPy, SciPy), so that no process it starts
# can import anything else. pytest and its dependencies live in a private, root-only venv that also
# sees the system packages; pip, setuptools, wheel and packaging (shipped with the base image) are
# then removed from the system interpreter, together with the pip and setuptools wheels bundled for
# ensurepip (importable from a zip path).
RUN pip install --no-cache-dir \
    numpy==1.26.4 \
    scipy==1.13.1 && \
    python -m venv --system-site-packages /opt/verifier && \
    /opt/verifier/bin/pip install --no-cache-dir --ignore-installed \
    pytest==8.4.1 \
    pytest-json-ctrf==0.3.5 && \
    python -m pip uninstall -y pip setuptools wheel packaging && \
    chmod 0700 /opt/verifier

RUN rm -f /usr/local/lib/python3.11/ensurepip/_bundled/*.whl

RUN mkdir -p /logs/verifier /root/results

COPY . /tests/
RUN chmod -R go-rwx /tests

WORKDIR /tests
