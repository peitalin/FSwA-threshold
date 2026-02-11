# Python Audit Scripts

These scripts provide high-precision audit computations and Rust/Python cross-checks.

## Setup

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r scripts/requirements.txt
```

## Run

```bash
python3 scripts/pino_niot_epsilon.py
python3 scripts/pino_niot_epsilon_discrete.py
python3 scripts/verify_rust_vs_python.py
```

Generated JSON artifacts are written to `docs/audit/`.
