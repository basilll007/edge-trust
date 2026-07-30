.PHONY: bootstrap run test lint clean

VENV_PY := .venv/Scripts/python.exe
ifeq (,$(wildcard $(VENV_PY)))
	VENV_PY := .venv/bin/python
endif

bootstrap:
	bash scripts/bootstrap.sh

run:
	bash scripts/run_all.sh

test:
	$(VENV_PY) -m pytest tests/ -v

lint:
	$(VENV_PY) -m ruff check .

clean:
	rm -rf logs/*.log results/diagnostics/* .pytest_cache .ruff_cache
