PYTHON ?= python3
PORT ?= 8501

.PHONY: setup pipeline dashboard test clean

## Install all dependencies
setup:
	$(PYTHON) -m pip install --upgrade pip
	$(PYTHON) -m pip install -r requirements.txt

## Part 1 -> 4: build the SQLite DB and write all analysis outputs to outputs/
pipeline:
	$(PYTHON) run_pipeline.py

## Launch the interactive dashboard (builds the DB first if it is missing)
dashboard:
	@test -f cell_counts.db || $(MAKE) pipeline
	@echo ""
	@if [ -n "$$CODESPACE_NAME" ]; then \
		echo ">>> Open the dashboard at: https://$$CODESPACE_NAME-$(PORT).$${GITHUB_CODESPACES_PORT_FORWARDING_DOMAIN:-app.github.dev}"; \
		echo ">>> (or use the 'Open in Browser' pop-up / the Ports tab)"; \
	else \
		echo ">>> Open the dashboard at: http://localhost:$(PORT)"; \
	fi
	@echo ""
	$(PYTHON) -m streamlit run dashboard.py --server.port $(PORT) --server.address 0.0.0.0 --server.headless true

## Run the test suite
test:
	$(PYTHON) -m pytest -q

clean:
	rm -rf cell_counts.db outputs .pytest_cache
