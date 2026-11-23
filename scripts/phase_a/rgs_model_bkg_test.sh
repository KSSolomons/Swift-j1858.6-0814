#!/bin/bash
# Test rgsproc's MODEL background (withbackgroundmodel=yes, template-based, noise-free) against the
# local background for a few intervals. Writes to products/<obsid>/rgs/bkgmodel_test/<interval>/ and
# leaves the production spectra untouched. Run after:  source scripts/sas_init.sh
# Compare with:  python scripts/phase_a/rgs_model_bkg_compare.py
set -e
: "${PROJECT_ROOT:?source scripts/sas_init.sh first}"
OBSID="${OBSID:-0865600201}"
RGS_DIR="${PROJECT_ROOT}/products/${OBSID}/rgs"
GTI_DIR="${PROJECT_ROOT}/products/${OBSID}/gti"
export SAS_CCF="${PROJECT_ROOT}/data/${OBSID}/ccf.cif"
export SAS_ODF=$(ls "${PROJECT_ROOT}/data/${OBSID}"/*SUM.SAS | head -n 1)
INTERVALS=("${@:-Full Persistent}")
[ $# -eq 0 ] && INTERVALS=(Full Persistent)

for name in "${INTERVALS[@]}"; do
    out="${RGS_DIR}/bkgmodel_test/${name}"
    mkdir -p "${out}"
    for inst in 1 2; do
        stem=$([ $inst -eq 1 ] && echo R1S004 || echo R2S005)
        work="${out}/rgs${inst}_tmp"
        rm -rf "${work}"; mkdir -p "${work}"; cd "${work}"
        cp -f "${RGS_DIR}"/P${OBSID}${stem}EVENLI0000.FIT "${RGS_DIR}"/P${OBSID}${stem}SRCLI_0000.FIT "${RGS_DIR}"/P${OBSID}${stem}merged0000.FIT .
        gtis=""
        [ -f "${RGS_DIR}/gti_rgs${inst}.fits" ] && cp -f "${RGS_DIR}/gti_rgs${inst}.fits" . && gtis="gti_rgs${inst}.fits"
        if [ "${name}" != "Full" ]; then
            cp -f "${GTI_DIR}/${name}_tt.fits" "gti_time.fits"
            gtis="${gtis:+${gtis} }gti_time.fits"
        fi
        echo "rgsproc RGS${inst} ${name} (model background) GTIs: ${gtis:-none}"
        rgsproc orders='1 2' bkgcorrect=no withbackgroundmodel=yes xpsfexcl=99 \
                auxgtitables="${gtis}" withinstexpids=yes instexpids="${stem}" \
                entrystage=3:filter finalstage=4:spectra > "${out}/rgsproc_rgs${inst}.log" 2>&1
        mv -f *SRSPEC* *BGSPEC* *MBSPEC* *RSPMAT* "${out}/" 2>/dev/null || true
        cd "${out}"; rm -rf "${work}"
    done
    ls "${out}"
done
