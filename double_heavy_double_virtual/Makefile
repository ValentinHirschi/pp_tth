PYTHON ?= python
.PHONY: check census independent regenerate regenerate-census

check: census
	$(PYTHON) -B check.py
	$(PYTHON) -B independent.py
	$(PYTHON) -B box_masters.py

independent:
	$(PYTHON) -B independent.py

census:
	$(PYTHON) -B census.py

regenerate:
	@test -n "$(OUT)" || { echo 'Set OUT to a fresh output directory outside target/.' >&2; exit 2; }
	$(PYTHON) -B regenerate.py "$(OUT)"

regenerate-census:
	@test -n "$(OUT)" || { echo 'Set OUT to a fresh output directory outside target/.' >&2; exit 2; }
	@mkdir -p "$(OUT)"
	cd .. && cargo build --release --locked --example double_heavy_qqbar_census
	cd .. && RAYON_NUM_THREADS=1 benchmarks/with-symbolica "$${CARGO_TARGET_DIR:-target}/release/examples/double_heavy_qqbar_census" "$(abspath $(OUT))/qqbar-routes.json"
	cd .. && RAYON_NUM_THREADS=1 benchmarks/with-symbolica "$${CARGO_TARGET_DIR:-target}/release/examples/double_heavy_qqbar_census" "$(abspath $(OUT))/gg-routes.json" --gg
	$(PYTHON) -B census.py --qqbar "$(OUT)/qqbar-routes.json" --gg "$(OUT)/gg-routes.json"
