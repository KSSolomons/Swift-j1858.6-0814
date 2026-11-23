# Source this (do not execute) before running any SAS script:
#     source scripts/sas_init.sh
#
# Sets up, in order: HEASoft (conda env henv) -> python 3.12 + perl 5.32 with Switch/Shell/CGI
# (conda env sas) -> XMM-SAS 22.1.0 (~/sas/xmmsas_*) -> CCF path -> project env (setup.env).
# Override locations with SAS_TOP / SAS_CCFPATH / CONDA_BASE before sourcing if needed.

CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
SAS_TOP="${SAS_TOP:-$HOME/sas}"
export SAS_CCFPATH="${SAS_CCFPATH:-$SAS_TOP/ccf}"

# 1. HEASoft (SAS needs FTOOLS initialised first)
export CONDA_PREFIX="${CONDA_BASE}/envs/henv"
export HEADASNOQUERY=1 HEADASPROMPT=/dev/null
# shellcheck disable=SC1091
source "${CONDA_PREFIX}/etc/conda/activate.d/heainit.sh" >/dev/null 2>&1 || echo "WARNING: HEASoft init failed" >&2

# 2. Python 3.12 + perl for SAS (put first on PATH)
export PATH="${CONDA_BASE}/envs/sas/bin:${PATH}"
export SAS_PERL="${CONDA_BASE}/envs/sas/bin/perl"
export SAS_PYTHON="${CONDA_BASE}/envs/sas/bin/python"

# 3. SAS
_sasdir=$(ls -d "${SAS_TOP}"/xmmsas_22.1.0-* 2>/dev/null | head -n 1)
if [ -n "${_sasdir}" ] && [ -f "${_sasdir}/setsas.sh" ]; then
    # shellcheck disable=SC1090
    source "${_sasdir}/setsas.sh" >/dev/null
else
    echo "WARNING: no SAS installation found under ${SAS_TOP}" >&2
fi
unset _sasdir

# 4. Project paths
# shellcheck disable=SC1091
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/setup.env"

echo "SAS_DIR=${SAS_DIR:-unset}  SAS_CCFPATH=${SAS_CCFPATH}  PROJECT_ROOT=${PROJECT_ROOT}  OBSID=${OBSID}"
