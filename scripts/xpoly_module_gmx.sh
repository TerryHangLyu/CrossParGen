#!/usr/bin/env bash

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=crosspargen_module_gmx.sh
source "$script_dir/crosspargen_module_gmx.sh" "$@"
