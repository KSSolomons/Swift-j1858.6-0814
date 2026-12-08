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
    # setsas.sh runs sasversion before the compat library below is on the path; that check fails harmlessly,
    # but would abort a caller running under `set -e`, so errexit is off while it runs.
    _errexit=${-//[^e]/}
    set +e
    source "${_sasdir}/setsas.sh" >/dev/null 2>&1
    [ -n "${_errexit}" ] && set -e
    unset _errexit
else
    echo "WARNING: no SAS installation found under ${SAS_TOP}" >&2
fi
unset _sasdir
if [ -d "${SAS_TOP}/compat" ]; then
    export LD_LIBRARY_PATH="${SAS_TOP}/compat:${LD_LIBRARY_PATH}"
fi
# 3b. The Ubuntu SAS build bundles libextra/libcfitsio.so.10 linked against Debian's libcurl-gnutls.so.4 (versioned
# symbols CURL_GNUTLS_3), which Arch/CachyOS does not have. ${SAS_TOP}/compat holds a link libcfitsio.so.10 ->
# HEASoft's (henv/heasoft/lib, same ABI .so.10, v4.7, linked to the system libcurl); put it first.
#     mkdir -p ~/sas/compat && ln -sf ~/miniforge3/envs/henv/heasoft/lib/libcfitsio.so.10 ~/sas/compat/

# 4. Project paths
# shellcheck disable=SC1091
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/setup.env"

echo "SAS_DIR=${SAS_DIR:-unset}  SAS_CCFPATH=${SAS_CCFPATH}  PROJECT_ROOT=${PROJECT_ROOT}  OBSID=${OBSID}"
