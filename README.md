# FusionAR-KB

Public knowledge base for RNA-seq gene fusions (paper-facing product). Separate from **FusionAR Clinical** (private, hospital-facing).

## Features

- **Dashboard**: multi-cohort fusion landscape, PS=high distributions, kinase retention, gene panels, CIViC clinical layer, target heatmap
- **Explore → Fusions**: search pairs, CIViC diagnostic/prognostic/therapeutic badges, retained domains, protein sequence
- **Explore → Cohorts**: cohort burden + count of clinically evidenced fusions
- **Explore → FTR**: Fusion Tumor Risk (min(TFB,K)/K) with Kaplan–Meier curves

## Requirements

| Component | Version |
|-----------|---------|
| Docker + Docker Compose | recommended for end users |
| Python | 3.12+ (data build / dev API) |
| Node.js | 22+ (dev web) |

## Quick start with Docker (recommended)

This is the easiest way for users cloning the repo from GitHub.

### 1. Get processed data

The app reads pre-built files from `data/processed/` (~140 MB). You need them before starting Docker.

**Option A — build from FusionAR-DB source** (if you have the parent data repo):

```bash
git clone https://github.com/YOUR_ORG/fusionar-kb.git
cd fusionar-kb

# Place or clone FusionAR-DB so these files exist one level up, e.g.:
#   ../ALL_Fusions_ES_Feb26.csv
#   ../ALL_Stats_May26.csv
#   ../nightly-AcceptedClinicalEvidenceSummaries.tsv
#   ../ReportGenes_TodasCohortes.xlsx
#   ../report/ftr_config.tsv

make build-data
```

**Option B — download a release tarball** (if you publish `data/processed` as a GitHub Release asset):

```bash
tar -xzf fusionar-kb-data.tar.gz -C data/processed
```

**Option C — Git LFS** (if you store processed data with LFS in the repo):

```bash
git lfs pull
```

### 2. Run

```bash
cp .env.example .env   # optional: change ports
docker compose up --build
```

| Service | URL |
|---------|-----|
| Web UI | http://localhost:3000 |
| API docs | http://localhost:8000/docs |
| Health | http://localhost:8000/health |

Stop with `Ctrl+C` or `docker compose down`.

### How it works

- **`api`** — FastAPI, serves JSON/parquet-backed endpoints on port 8000
- **`web`** — Next.js; proxies `/api/*` to the API container (no CORS setup needed)
- **`data/processed`** — mounted read-only into the API container

Change host ports in `.env`:

```env
WEB_PORT=3000
API_PORT=8000
```

## Development (without Docker)

```bash
# 1. Build processed JSON from parent FusionAR-DB data
python3 -m venv .venv
.venv/bin/pip install -r api/requirements.txt -r scripts/requirements-build.txt
.venv/bin/python scripts/build_data.py

# 2. API
.venv/bin/uvicorn api.main:app --reload --port 8000

# 3. Web (another terminal)
cd web && npm install && npm run dev
```

Open http://localhost:3000 — the Next.js dev server proxies API calls to `http://127.0.0.1:8000`.

## Publishing on GitHub

Suggested layout for a public repo:

```
fusionar-kb/
├── api/                  # FastAPI backend
├── web/                  # Next.js frontend
├── scripts/build_data.py # ETL (needs FusionAR-DB raw files)
├── data/processed/       # built artifacts (see below)
├── docker-compose.yml
├── Dockerfile.api
└── README.md
```

### What to commit

| Path | GitHub strategy |
|------|-----------------|
| Source code (`api/`, `web/`, `scripts/`) | commit normally |
| `data/processed/` (~140 MB) | **Git LFS**, **release tarball**, or private download — too large for plain git in many cases |
| Raw FusionAR-DB CSVs | usually **not** public; keep private and only publish processed JSON |

### Suggested release workflow

1. Run `make build-data` locally when raw data updates.
2. Create a GitHub Release with `fusionar-kb-data-YYYYMMDD.tar.gz` containing `data/processed/`.
3. Document the download URL in the README (see Option B above).

### Optional: GitHub Actions (build images)

```yaml
# .github/workflows/docker.yml
name: Docker
on: [push, pull_request]
jobs:
  build:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v4
      - run: mkdir -p data/processed && touch data/processed/.gitkeep
      - run: docker compose build
```

CI can validate image builds without shipping real data (API will return errors until data is mounted).

## Optional: ARRIBA fusion plots

Per-event fusion diagrams need extra files not included in `data/processed/`:

- Full `ALL_Fusions_ES_Feb26.csv` (parent FusionAR-DB repo)
- `exons-arriba.RData` (ARRIBA annotation bundle)
- R + `Rscript` in the API container

Mount them when running Docker:

```yaml
# docker-compose.override.yml
services:
  api:
    volumes:
      - /path/to/FusionAR-DB/ALL_Fusions_ES_Feb26.csv:/data/ALL_Fusions_ES_Feb26.csv:ro
      - /path/to/exons-arriba.RData:/data/exons-arriba.RData:ro
    environment:
      FUSIONAR_DB_ROOT: /data
      FUSIONAR_FUSIONS_CSV: /data/ALL_Fusions_ES_Feb26.csv
      FUSIONAR_EXONS_RDATA: /data/exons-arriba.RData
```

Everything else in the app works without these files.

## Data sources (parent repo)

- `ALL_Fusions_ES_Feb26.csv`
- `ALL_Stats_May26.csv`
- `nightly-AcceptedClinicalEvidenceSummaries.tsv` (CIViC)
- `ReportGenes_TodasCohortes.xlsx`
- `report/ftr_config.tsv`

Override the source directory:

```bash
FUSIONAR_DB_ROOT=/path/to/FusionAR-DB python scripts/build_data.py
```

## Paper scope

This repository is the public KB only. Patient-level reports and QC scoring live in **FusionAR Clinical** (not included here).
