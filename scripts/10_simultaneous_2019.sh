#!/bin/bash
# SCRIPT: 10_simultaneous_2019.sh
# Strictly simultaneous EPIC-pn and NuSTAR spectra of the 2019 pairs, for the joint 2019 SED (Phase D).
#
# Why: XMM and NuSTAR overlap for only ~half of each 2019 observation and the source flares ~100x in minutes,
# so full-observation spectra average different flux states (joint-fit cross-normalisation ~1.7, 2026-12-08).
# Steps per pair: simultaneous_gti.py (GTI intersection) -> pn source / background spectra with GTI(...,TIME),
# backscale, rmfgen, arfgen (same selections as 08) -> nuproducts with usrgtifile (in NUSTAR_WORK, a Linux
# filesystem: NuSTARDAS needs symbolic links, which exFAT refuses) -> ftgrouppha opt.
# Needs: 08 and 09 already run (pn_clean.evt; NuSTAR pipeline output in NUSTAR_WORK/<nuobsid>/pipe).
# Output: products/<xmm>/pn/spec_simult/, products/<nustar>/nustar/spec_simult/ (same file names as spec/).
# Usage: bash scripts/10_simultaneous_2019.sh   (both pairs)
set -e
PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export PROJECT_ROOT
NUSTAR_WORK="${NUSTAR_WORK:-${HOME}/nustar_work}"
PAIRS=("0831791201:90501309002" "0831791701:90501309004")

for p in "${PAIRS[@]}"; do
    XO=${p%%:*}; NO=${p##*:}
    "${HOME}/miniforge3/envs/spex/bin/python" "${PROJECT_ROOT}/scripts/simultaneous_gti.py" "${XO}" "${NO}" "${NUSTAR_WORK}"

    # ---- pn (SAS; subshell so the SAS and HEASoft environments do not mix)
    (
    export OBSID="${XO}"
    # shellcheck disable=SC1091
    source "${PROJECT_ROOT}/scripts/sas_init.sh" > /dev/null
    # shellcheck disable=SC1091
    source "${PROJECT_ROOT}/scripts/sas_common.sh"
    GTI="${PN_DIR}/simult/gti_xmm.fits"
    SPEC_DIR="${PN_DIR}/spec_simult"
    mkdir -p "${SPEC_DIR}"
    cd "${SPEC_DIR}"
    BASE="(FLAG==0)&&(PI in [500:15000])&&(PATTERN<=4)&&GTI(${GTI},TIME)"
    extract_spectrum "${SPEC_DIR}/pn_source_spectrum.fits" "$(build_src_filter "${BASE}")"
    extract_spectrum "${SPEC_DIR}/pn_bkg_spectrum.fits" "${BASE} && ${BKG_RAWX_FILTER}"
    backscale spectrumset="${SPEC_DIR}/pn_source_spectrum.fits" badpixlocation="${CLEAN_EVT_FILE}"
    backscale spectrumset="${SPEC_DIR}/pn_bkg_spectrum.fits" badpixlocation="${CLEAN_EVT_FILE}"
    rmfgen spectrumset="${SPEC_DIR}/pn_source_spectrum.fits" rmfset="${SPEC_DIR}/pn_rmf.rmf"
    generate_arf "${SPEC_DIR}/pn_source_spectrum.fits" "${SPEC_DIR}/pn_arf.arf" "${SPEC_DIR}/pn_rmf.rmf" "${BASE}"
    ftgrouppha infile="${SPEC_DIR}/pn_source_spectrum.fits" outfile="${SPEC_DIR}/pn_source_spectrum_grp.pha" \
        grouptype=opt respfile="${SPEC_DIR}/pn_rmf.rmf" backfile="${SPEC_DIR}/pn_bkg_spectrum.fits" clobber=yes
    for k in RESPFILE BACKFILE ANCRFILE; do fparkey "none" "${SPEC_DIR}/pn_source_spectrum_grp.pha[1]" "${k}"; done
    ) > "${PROJECT_ROOT}/products/${XO}/pn/simult/extract.log" 2>&1
    echo "${XO}: pn done"

    # ---- NuSTAR (HEASoft)
    (
    export HEADASNOQUERY=1 HEADASPROMPT=/dev/null
    export HEADAS="${HEADAS:-${HOME}/miniforge3/envs/henv/heasoft}"
    # shellcheck disable=SC1091
    source "${HEADAS}/headas-init.sh"
    export CALDB="${CALDB:-$HOME/caldb}" CALDBCONFIG="${CALDBCONFIG:-$HOME/caldb/caldb.config}"
    export CALDBALIAS="${CALDBALIAS:-$HOME/caldb/alias_config.fits}"
    OUT="${NUSTAR_WORK}/${NO}/spec_simult"
    FINAL="${PROJECT_ROOT}/products/${NO}/nustar/spec_simult"
    REG="${PROJECT_ROOT}/products/${NO}/nustar/spec"
    mkdir -p "${OUT}" "${FINAL}"
    cp "${PROJECT_ROOT}/products/${NO}/nustar/simult/gti_nustar.fits" "${OUT}/"
    cd "${OUT}"
    for m in A B; do
        nuproducts indir="${NUSTAR_WORK}/${NO}/pipe" instrument="FPM${m}" steminputs="nu${NO}" outdir="${OUT}" \
            srcregionfile="${REG}/src.reg" bkgregionfile="${REG}/bkg.reg" bkgextract=yes \
            usrgtifile="${OUT}/gti_nustar.fits" imagefile=NONE lcfile=NONE bkglcfile=NONE \
            runmkarf=yes runmkrmf=yes clobber=yes > "${OUT}/nuproducts_${m}.log" 2>&1
        S="${OUT}/nu${NO}${m}01_sr"
        ftgrouppha infile="${S}.pha" outfile="${S}_grp.pha" grouptype=opt respfile="${S}.rmf" \
            backfile="${OUT}/nu${NO}${m}01_bk.pha" clobber=yes
        for k in RESPFILE BACKFILE ANCRFILE; do fparkey "none" "${S}_grp.pha[1]" "${k}"; done
        cp "${S}.pha" "${S}_grp.pha" "${S}.rmf" "${S}.arf" "${OUT}/nu${NO}${m}01_bk.pha" \
           "${OUT}/nuproducts_${m}.log" "${FINAL}/"
    done
    )
    echo "${NO}: NuSTAR done"
done
