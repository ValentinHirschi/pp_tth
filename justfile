# Tasks of a checkout of pp_tth (https://github.com/casey/just): `just --list` shows them.
# The Python environment is the active virtual environment, else `.venv` in this checkout.

set positional-arguments

venv := env_var_or_default("VIRTUAL_ENV", justfile_directory() / ".venv")
python := venv / "bin" / "python"

export PATH := venv / "bin" + ":" + env_var("PATH")
# Keeps Symbolica's greeting out of the output.
export SYMBOLICA_HIDE_BANNER := "1"

# List the recipes
default:
    @just --list

# The environment, with what the builds need
_environment:
    #!/usr/bin/env bash
    set -euo pipefail
    if [ ! -x "{{ python }}" ]; then
        echo "creating the virtual environment {{ venv }}"
        python3 -m venv "{{ venv }}"
    fi
    "{{ python }}" -m pip install --quiet "maturin>=1.9,<2" "numpy>=1.21"

# Build the calculator, program and Python package, into the environment (the active one, else .venv); the first build takes about two CPU hours
dev-install: _environment
    #!/usr/bin/env bash
    set -euo pipefail
    # From inside the folder: cargo takes RustFlow's settings in evaluation/.cargo only there.
    (cd evaluation && cargo build --release --locked --bin pp_tth_eval)
    (cd evaluation/python && VIRTUAL_ENV="{{ venv }}" "{{ venv }}/bin/maturin" develop --release --locked)
    ln -sfn "$(just _target evaluation)/release/pp_tth_eval" "{{ venv }}/bin/pp_tth"
    echo
    echo "The program pp_tth and the Python module pp_tth are installed in {{ venv }}."
    echo "The older calls for one event (full_virtual and others) are not needed for any term of 'pp_tth terms'; 'just dev-install-one-event' adds them."
    echo "The complete two-loop part needs data: pp_tth data status"
    if [ "${VIRTUAL_ENV:-}" != "{{ venv }}" ]; then
        echo "Activate it with: source {{ venv }}/bin/activate"
    fi

# Add the older calls for one event; with Symbolica, about two CPU hours
dev-install-one-event: _environment
    #!/usr/bin/env bash
    set -euo pipefail
    cargo build --release --locked --bin pp_tth
    (cd python && VIRTUAL_ENV="{{ venv }}" "{{ venv }}/bin/maturin" develop --release --locked)
    ln -sfn "$(just _target .)/release/pp_tth" "{{ venv }}/bin/pp_tth_one_event"
    echo "The program pp_tth_one_event and the calls for one event in the module pp_tth are installed in {{ venv }}."

# The target directory of a workspace as cargo sees it ($CARGO_TARGET_DIR, a configured one, or ./target)
_target workspace:
    @cargo metadata --format-version 1 --no-deps --manifest-path "{{ workspace }}/Cargo.toml" | "{{ python }}" -c 'import json, sys; print(json.load(sys.stdin)["target_directory"])'

# Run the Rust and the Python tests of the calculator
test: test-rust test-python

# The Rust tests of the calculator and of the crates below it
test-rust:
    cd evaluation && cargo test --release --locked -p pp_tth_evaluation
    cargo test --release --locked --manifest-path twoloop_data/Cargo.toml
    cargo test --release --locked --manifest-path oneloop_live/Cargo.toml
    cargo test --release --locked --manifest-path quark_nl1/Cargo.toml

# The tests of the Python package, after `just dev-install`
test-python:
    "{{ python }}" -m pip install --quiet pytest
    "{{ python }}" -B -m pytest -p no:cacheprovider python/tests

# The Rust and the Python tests of the calls for one event, after `just dev-install-one-event`; long
test-one-event:
    #!/usr/bin/env bash
    set -euo pipefail
    cargo test --release --locked -p pp-tth --lib --bins --tests
    extension=$("{{ python }}" -c 'import pp_tth._one_event as m; print(m.__file__)')
    for script in digits bad_requests two_loop_light_finite full_gluon_poles_one_call; do
        echo "tests/$script.py"
        "{{ python }}" -B "tests/$script.py" "{{ venv }}/bin/pp_tth_one_event" "$extension"
    done

# The complete two-loop part against published numbers, after `just dev-install` and `pp_tth data fetch`; about 5,000 CPU seconds, 32 GiB
test-two-loop cases="quarks-T2,quarks-N600,gluons-N600":
    PP_TTH_TWO_LOOP_TESTS="{{ cases }}" "{{ python }}" -B -m pytest -p no:cacheprovider -s python/tests/test_two_loop.py

# All terms but the long ones at the five published points and a random one, with the time per term
examples:
    "{{ python }}" -B example/steer.py
