PYTHON ?= python3

.PHONY: check verify-upstream
check:
	$(PYTHON) -B integrity.py
	$(PYTHON) -B run.py --check
	$(PYTHON) -B -m unittest discover -s . -p 'test_*.py'

verify-upstream:
	$(PYTHON) -B freeze.py --verify
