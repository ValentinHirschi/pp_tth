#!/usr/bin/env bash
# Build the pinned official ttH implementation and the optional local driver in a new directory.
set -euo pipefail
: "${1:?Usage: bash build.sh NEW_DIRECTORY [COMPILE_JOBS] [false|true COLLECT_STATISTICS]}"
new_dir=$1
jobs=${2:-8}
collect_statistics=${3:-false}
source_dir=$(cd "$(dirname "$0")" && pwd)
mkdir "$new_dir"
work=$(cd "$new_dir" && pwd)
fetch() {
    local url=$1 sha=$2 dest=$3
    git init -q "$dest"
    git -C "$dest" fetch -q --depth 1 "$url" "$sha"
    git -C "$dest" checkout -q --detach FETCH_HEAD
    test "$(git -C "$dest" rev-parse HEAD)" = "$sha"
}
fetch https://gitlab.com/pentagon-functions/PentagonFunctions-cpp.git f7c3dca2fd4b1e697a3f73edf863f7cc5f71e8c6 "$work/source"
fetch https://gitlab.com/VasilySotnikov/Li2pp.git 441f83ab25294d6f711b2f63748eb84974506a68 "$work/source/subprojects/Li2++"
qd_tar=qd-2.3.24.tar.gz
curl --fail --location --silent --show-error "https://www.davidhbailey.com/dhbsoftware/$qd_tar" -o "$work/$qd_tar"
(cd "$work" && printf '%s  %s\n' a47b6c73f86e6421e86a883568dd08e299b20e36c11a99bdfbe50e01bde60e38 "$qd_tar" | sha256sum --check && tar xzf "$qd_tar")
(cd "$work/qd-2.3.24" && bash configure --prefix="$work/qd" --disable-fortran --enable-shared && make -j"$jobs" && make install)
export PKG_CONFIG_PATH="$work/qd/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
"${PKG_CONFIG:-pkg-config}" --modversion qd
meson setup "$work/build" "$work/source" --wrap-mode=nodownload -Dhigh-precision=true -Dcollect_statistics="$collect_statistics" -Dexamples=false -Dm0_set=disabled -Dm1_set=disabled -Dm1_decay_set=disabled -DttH_Nf_set=enabled
ninja -C "$work/build" -j"$jobs" libPentagonFunctions.so
"${CXX:-c++}" -std=c++17 -O3 -pthread -I"$work/source/src" -I"$work/source/external" -I"$work/build" -I"$work/qd/include" -I"$work/source/subprojects/Li2++/include" -I"$work/build/subprojects/Li2++" "$source_dir/evaluate.cpp" -L"$work/build" -L"$work/qd/lib" -Wl,-rpath,"$work/build" -Wl,-rpath,"$work/qd/lib" -Wl,-rpath-link,"$work/build/subprojects/Li2++/src" -lPentagonFunctions -lqd -o "$work/evaluate"
if [[ "$collect_statistics" == true ]]; then
    "${CXX:-c++}" -std=c++17 -O2 -pthread -I"$work/source/src" -I"$work/source/external" -I"$work/build" -I"$work/qd/include" -I"$work/source/subprojects/Li2++/include" -I"$work/build/subprojects/Li2++" "$source_dir/path_probe.cpp" -L"$work/build" -L"$work/qd/lib" -Wl,-rpath,"$work/build" -Wl,-rpath,"$work/qd/lib" -Wl,-rpath-link,"$work/build/subprojects/Li2++/src" -lPentagonFunctions -lqd -o "$work/path_probe"
fi
printf '%s\n' "$work/evaluate"
