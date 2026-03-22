PYTHON ?= python3

.PHONY: setup pipeline dashboard clean help

help:
	@echo "Available targets:"
	@echo "  make setup      - Install dependencies"
	@echo "  make pipeline   - Run entire data pipeline"
	@echo "  make dashboard  - Start the Shiny dashboard"

setup:
	@echo "Installing dependencies"
	$(PYTHON) -m pip install -r requirements.txt
	@echo "Setup complete"

pipeline:
	@echo "Running Complete Data Pipeline"
	$(PYTHON) run_pipeline.py
	@echo "Pipeline complete"

dashboard:
	@echo "Starting Shiny dashboard"
	@echo "Open http://127.0.0.1:8000 in your browser"
	$(PYTHON) -m shiny run dashboard.py --port 8000

