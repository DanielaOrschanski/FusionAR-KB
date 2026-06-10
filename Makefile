.PHONY: help build-data up up-d down logs

help:
	@echo "FusionAR-KB — common commands"
	@echo "  make build-data   Build data/processed from FusionAR-DB source files"
	@echo "  make up           docker compose up --build"
	@echo "  make up-d         docker compose up --build -d"
	@echo "  make down         docker compose down"
	@echo "  make logs         docker compose logs -f"

build-data:
	python3 -m venv .venv
	.venv/bin/pip install -r api/requirements.txt -r scripts/requirements-build.txt
	.venv/bin/python scripts/build_data.py

up:
	docker compose up --build

up-d:
	docker compose up --build -d

down:
	docker compose down

logs:
	docker compose logs -f
