# Tasks of a checkout of pp_tth (https://github.com/casey/just): `just --list` shows them.
# The Python environment is the active virtual environment, else `.venv` in this checkout.

set positional-arguments

venv := env_var_or_default("VIRTUAL_ENV", justfile_directory() / ".venv")
python := venv / "bin" / "python"

export PATH := venv / "bin" + ":" + env_var("PATH")
# Not needed by any term of today; keeps Symbolica's greeting out of the output of the older calls.
export SYMBOLICA_HIDE_BANNER := "1"

# List the recipes
default:
    @just --list

# Build the programs and the Python package into the environment (the active one, else .venv)
dev-install:
    #!/usr/bin/env bash
    set -euo pipefail
    if [ ! -x "{{ python }}" ]; then
        echo "creating the virtual environment {{ venv }}"
        python3 -m venv "{{ venv }}"
    fi
    "{{ python }}" -m pip install --quiet "maturin>=1.9,<2" "numpy>=1.21"
    # the calculator: about nine CPU minutes, no Symbolica
    cargo build --release --locked --manifest-path evaluation/Cargo.toml --bin pp_tth_eval
    (cd evaluation/python && VIRTUAL_ENV="{{ venv }}" "{{ venv }}/bin/maturin" develop --release --locked)
    ln -sfn "$(just _target evaluation)/release/pp_tth_eval" "{{ venv }}/bin/pp_tth"
    # the calls for one event: with Symbolica, about two CPU hours
    cargo build --release --locked --bin pp_tth
    (cd python && VIRTUAL_ENV="{{ venv }}" "{{ venv }}/bin/maturin" develop --release --locked)
    ln -sfn "$(just _target .)/release/pp_tth" "{{ venv }}/bin/pp_tth_one_event"
    echo
    echo "The programs pp_tth and pp_tth_one_event and the Python module pp_tth are installed in {{ venv }}."
    if [ "${VIRTUAL_ENV:-}" != "{{ venv }}" ]; then
        echo "Activate it with: source {{ venv }}/bin/activate"
    fi

# The target directory of a workspace as cargo sees it ($CARGO_TARGET_DIR, a configured one, or ./target)
_target workspace:
    @cargo metadata --format-version 1 --no-deps --manifest-path "{{ workspace }}/Cargo.toml" | "{{ python }}" -c 'import json, sys; print(json.load(sys.stdin)["target_directory"])'

# Run the Rust and the Python tests
test: test-rust test-python

# The tests of the library, of the program and of the crates below them
test-rust:
    cargo test --release --locked --manifest-path evaluation/Cargo.toml -p pp_tth_evaluation
    cargo test --release --locked -p pp-tth --lib --bins --tests
    cargo test --release --locked --manifest-path oneloop_live/Cargo.toml
    cargo test --release --locked --manifest-path quark_nl1/Cargo.toml

# The tests of the Python package and of the calls for one event, after `just dev-install`
test-python:
    #!/usr/bin/env bash
    set -euo pipefail
    "{{ python }}" -m pip install --quiet pytest
    "{{ python }}" -B -m pytest -p no:cacheprovider python/tests
    extension=$("{{ python }}" -c 'import pp_tth._one_event as m; print(m.__file__)')
    for script in digits bad_requests two_loop_light_finite full_gluon_poles_one_call; do
        echo "tests/$script.py"
        "{{ python }}" -B "tests/$script.py" "{{ venv }}/bin/pp_tth_one_event" "$extension"
    done

# All terms of today at the five published points and a random one, with the time per term
examples:
    "{{ python }}" -B example/steer.py
