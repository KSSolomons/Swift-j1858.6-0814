#!/bin/bash
# SCRIPT: 08_extract_2019_pn.sh
# Full-observation EPIC-pn spectrum of a 2019 observation (0831791201 or 0831791701), for the 2019
# broadband SED (Phase D photoionisation modelling). Same selections as the 2020 extraction (05):
# source RAWX 27-47, background RAWX 2-4, FLAG==0, PATTERN<=4, PI 500-15000, `opt` grouping.
#
# Differences from 2020:
#   * No flare filter. 02_filter_high_background.sh builds its flare light curve from the WHOLE CCD at
#     10-12 keV; in timing mode that includes the source, and the 2019 source flares (up to 15-39 c/s per
#     100 s) correlate with it (r = 0.62-0.67), so it would cut source flares. The background columns
#     (RAWX 2-4, 10-12 keV) are quiet in both 2019 observations (median 0, max 2 counts / 30 s) and
#     uncorrelated with the source (|r| < 0.05): there is no background flaring to remove.
#   * No barycentring and no interval GTIs: only the Full spectrum, which matches the 2019 RGS spectra.
#   * No pile-up: the 2019 rates are lower than 2020 (median 1.4-2.0 c/s, max 39 c/s in 100 s).
#
# Usage:  source scripts/sas_init.sh;  OBSID=0831791201 bash scripts/08_extract_2019_pn.sh
# Output: products/<obsid>/pn/pn_clean.evt, products/<obsid>/pn/spec/pn_{source_spectrum,bkg_spectrum}.fits,
#         pn_rmf.rmf, pn_arf.arf, pn_source_spectrum_grp.pha

source "$(dirname "$0")/sas_common.sh"
set -e

BASE_FILTER_EXPR="(FLAG==0)&&(PI in [500:15000])&&(PATTERN<=4)"
GROUP_TYPE="opt"

PN_EVT_FILE=$(find "${PN_DIR}" -maxdepth 1 -name "*EPN*TimingEvts.ds" -type f | head -n 1)
[ -n "${PN_EVT_FILE}" ] || { echo "ERROR: no *EPN*TimingEvts.ds in ${PN_DIR}"; exit 1; }
echo "Event file: ${PN_EVT_FILE}"

# Clean event list: the timing-mode science selection of 02, without a flare GTI.
evselect table="${PN_EVT_FILE}" withfilteredset=yes filteredset="${CLEAN_EVT_FILE}" \
    destruct=yes keepfilteroutput=yes expression="#XMMEA_EP && (PATTERN<=4) && (PI>200)"

mkdir -p "${SPEC_DIR}"
SRC_SPEC="${SPEC_DIR}/pn_source_spectrum.fits"
BKG_SPEC="${SPEC_DIR}/pn_bkg_spectrum.fits"
RMF_FILE="${SPEC_DIR}/pn_rmf.rmf"
ARF_FILE="${SPEC_DIR}/pn_arf.arf"
GRP_SPEC_FILE="${SPEC_DIR}/pn_source_spectrum_grp.pha"

SRC_FILTER=$(build_src_filter "${BASE_FILTER_EXPR}")
BKG_FILTER="${BASE_FILTER_EXPR} && ${BKG_RAWX_FILTER}"

extract_spectrum "${SRC_SPEC}" "${SRC_FILTER}"
extract_spectrum "${BKG_SPEC}" "${BKG_FILTER}"
backscale spectrumset="${SRC_SPEC}" badpixlocation="${CLEAN_EVT_FILE}"
backscale spectrumset="${BKG_SPEC}" badpixlocation="${CLEAN_EVT_FILE}"
rmfgen spectrumset="${SRC_SPEC}" rmfset="${RMF_FILE}"
generate_arf "${SRC_SPEC}" "${ARF_FILE}" "${RMF_FILE}" "${BASE_FILTER_EXPR}"

ftgrouppha infile="${SRC_SPEC}" outfile="${GRP_SPEC_FILE}" grouptype="${GROUP_TYPE}" \
           respfile="${RMF_FILE}" backfile="${BKG_SPEC}" clobber=yes
fparkey "none" "${GRP_SPEC_FILE}[1]" RESPFILE
fparkey "none" "${GRP_SPEC_FILE}[1]" BACKFILE
fparkey "none" "${GRP_SPEC_FILE}[1]" ANCRFILE
echo "Done: ${SPEC_DIR}"
