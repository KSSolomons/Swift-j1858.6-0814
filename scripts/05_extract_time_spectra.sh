#!/bin/bash
#
# SCRIPT: 05_extract_time_spectra.sh
#
# DESCRIPTION:
# Extracts ALL EPIC-pn spectra (Full, time intervals, eclipse, flux-resolved) with ONE
# configuration. Time selections come from GTI files written by
#     python scripts/make_interval_gtis.py
# (products/<obsid>/gti/<name>_tdb.fits; barycentred, matching pn_clean.evt). The RGS scripts
# use the *_tt.fits twins of the same GTIs, so pn and RGS see identical time selections.
#
# Replaces the old split between 04_extract_spectrum.sh (Full), this script (tabgtigen on
# hand-typed TIME expressions) and 06_extract_flux_resolved_spectra.sh (1 s background-subtracted
# flux split, biased). See docs/phase_a_results.md section A2.
#
# Source RAWX / background RAWX come from sas_common.sh (SRC 27-47, BKG 2-4 since 2026-11-23).
# Background is extracted with the SAME GTI as the source (time-matched).
#
# Outputs (all in products/<obsid>/pn/spec/, names the SPEX/XSPEC tools already expect):
#   Full:     pn_source_spectrum.fits  pn_bkg_spectrum.fits  pn_rmf.rmf  pn_arf.arf  pn_source_spectrum_grp.pha
#   <name>:   pn_source_<name>.fits    pn_bkg_<name>.fits    pn_rmf_<name>.rmf  pn_arf_<name>.arf  pn_source_<name>_grp.pha
# Grouping: ftgrouppha grouptype=opt (Kaastra & Bleeker 2016), no minimum counts.
#
# Any existing pn/spec directory is MOVED to pn/spec_superseded_<timestamp>/ first (not deleted).
#
################################################################################

source "$(dirname "$0")/sas_common.sh"

# --- CONFIGURATION ---
INTERVALS=(Full Persistent Shallow Dipping Eclipse Dipping_LowFlux Dipping_HighFlux)
GTI_DIR="${PROJECT_ROOT}/products/${OBSID}/gti"
BASE_FILTER_EXPR="(FLAG==0)&&(PI in [500:15000])&&(PATTERN<=4)"
GROUP_TYPE="opt"
# --- END CONFIGURATION ---

set -e

for name in "${INTERVALS[@]}"; do
    if [ ! -f "${GTI_DIR}/${name}_tdb.fits" ]; then
        echo "ERROR: ${GTI_DIR}/${name}_tdb.fits missing. Run: python scripts/make_interval_gtis.py"
        exit 1
    fi
done
if [ ! -f "${CLEAN_EVT_FILE}" ]; then
    echo "ERROR: Could not find clean event file: ${CLEAN_EVT_FILE}"
    exit 1
fi

if [ -d "${SPEC_DIR}" ] && [ -n "$(ls -A "${SPEC_DIR}")" ]; then
    ARCHIVE="${PN_DIR}/spec_superseded_$(date +%Y%m%d_%H%M%S)"
    echo "Moving existing ${SPEC_DIR} -> ${ARCHIVE}"
    mv "${SPEC_DIR}" "${ARCHIVE}"
fi
mkdir -p "${SPEC_DIR}"

echo "--- pn extraction: SRC '${SRC_RAWX_FILTER_STD}', BKG '${BKG_RAWX_FILTER}', grouping ${GROUP_TYPE} ---"

for name in "${INTERVALS[@]}"; do
    echo ""
    echo "=========================================================="
    echo "Interval: ${name}"
    echo "=========================================================="
    if [ "${name}" == "Full" ]; then
        SRC_SPEC="${SPEC_DIR}/pn_source_spectrum.fits"
        BKG_SPEC="${SPEC_DIR}/pn_bkg_spectrum.fits"
        RMF_FILE="${SPEC_DIR}/pn_rmf.rmf"
        ARF_FILE="${SPEC_DIR}/pn_arf.arf"
        GRP_SPEC_FILE="${SPEC_DIR}/pn_source_spectrum_grp.pha"
    else
        SRC_SPEC="${SPEC_DIR}/pn_source_${name}.fits"
        BKG_SPEC="${SPEC_DIR}/pn_bkg_${name}.fits"
        RMF_FILE="${SPEC_DIR}/pn_rmf_${name}.rmf"
        ARF_FILE="${SPEC_DIR}/pn_arf_${name}.arf"
        GRP_SPEC_FILE="${SPEC_DIR}/pn_source_${name}_grp.pha"
    fi
    GTI_FILTER_EXPR="gti(${GTI_DIR}/${name}_tdb.fits:STDGTI,TIME)"

    SRC_FILTER=$(build_src_filter "${BASE_FILTER_EXPR}" "${GTI_FILTER_EXPR}")
    BKG_FILTER="${BASE_FILTER_EXPR} && ${BKG_RAWX_FILTER} && ${GTI_FILTER_EXPR}"

    extract_spectrum "${SRC_SPEC}" "${SRC_FILTER}"
    extract_spectrum "${BKG_SPEC}" "${BKG_FILTER}"
    backscale spectrumset="${SRC_SPEC}" badpixlocation="${CLEAN_EVT_FILE}"
    backscale spectrumset="${BKG_SPEC}" badpixlocation="${CLEAN_EVT_FILE}"
    rmfgen spectrumset="${SRC_SPEC}" rmfset="${RMF_FILE}"
    generate_arf "${SRC_SPEC}" "${ARF_FILE}" "${RMF_FILE}" "${BASE_FILTER_EXPR}" "${GTI_FILTER_EXPR}"

    ftgrouppha infile="${SRC_SPEC}" outfile="${GRP_SPEC_FILE}" grouptype="${GROUP_TYPE}" \
               respfile="${RMF_FILE}" backfile="${BKG_SPEC}" clobber=yes
    # Strip paths so PyXspec does not auto-load files from the wrong directory
    fparkey "none" "${GRP_SPEC_FILE}[1]" RESPFILE
    fparkey "none" "${GRP_SPEC_FILE}[1]" BACKFILE
    fparkey "none" "${GRP_SPEC_FILE}[1]" ANCRFILE
    echo "Finished: ${name}"
done

echo ""
echo "Done. Check with: python scripts/check_spectra.py"
