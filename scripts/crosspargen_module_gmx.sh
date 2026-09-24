#!/usr/bin/env bash
set -euo pipefail

# Load a site-provided GROMACS only inside this subprocess. This prevents
# module-provided Python packages from replacing CrossParGen's Conda interpreter.
if ! type module >/dev/null 2>&1; then
  for module_init in \
    /etc/profile.d/modules.sh \
    /usr/share/Modules/init/bash \
    /shared/opt/lmod/lmod/init/bash
  do
    if [[ -r "$module_init" ]]; then
      # shellcheck disable=SC1090
      source "$module_init"
      break
    fi
  done
fi

if ! type module >/dev/null 2>&1; then
  echo "CrossParGen: no environment-modules/Lmod command is available" >&2
  exit 127
fi

if [[ "${CROSSPARGEN_MODULE_PURGE:-0}" == "1" ]]; then
  module purge
fi
module load "${CROSSPARGEN_GROMACS_MODULE:-GROMACS}"

gmx_bin="${CROSSPARGEN_MODULE_GMX_BIN:-}"
if [[ -z "$gmx_bin" ]]; then
  gmx_bin="$(type -P gmx || type -P gmx_mpi || true)"
fi
if [[ -z "$gmx_bin" || ! -x "$gmx_bin" ]]; then
  echo "CrossParGen: the loaded module did not provide gmx or gmx_mpi" >&2
  exit 127
fi

exec "$gmx_bin" "$@"
