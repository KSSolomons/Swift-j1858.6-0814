#!/bin/bash
# SCRIPT: 09_nustar_2019.sh
# NuSTAR FPMA/FPMB spectra of the observations simultaneous with the 2019 XMM pointings, for the 2019 SED
# (Phase D): 90501309002 (with XMM 0831791201, 2019-03-23/24) and 90501309004 (with 0831791701, 2019-04-13/14).
#
# Why: the 2019 pn spectrum alone cannot fix the ionising luminosity. ~90% of the source sits behind ~1e24 cm^-2
# and the pn absorber models differ by up to 2.5x in L_ion (pn_sed_2019.py, 2026-12-08). Above 10 keV
# NuSTAR sees through that absorber.
#
# Steps: nupipeline (reprocess with the current CALDB) -> nuproducts (spectra, RMF, ARF) -> ftgrouppha opt.
# Source: circle of SRC_RADIUS around the XMM position. Background: circle of BKG_RADIUS on the same detector,
# BKG_DDEC away (check it on the cleaned event image in NUSTAR_WORK/<nuobsid>/pipe; move it if it hits stray light).
#
# Work folder: NUSTAR_WORK (default ~/nustar_work), on a Linux filesystem. NuSTARDAS tasks create symbolic links in
# their working folder, which exFAT (the project drive) refuses ("Operation not permitted", nuattcorr, 2026-12-08).
# The pipeline output stays there; only the spectra, responses and regions are copied to products/<nuobsid>/nustar/spec.
#
# Needs: HEASoft (henv, includes NuSTARDAS) and the NuSTAR CALDB at ~/caldb (goodfiles tarball).
# Usage: bash scripts/09_nustar_2019.sh [nuobsid ...]   (default: both)
set -e
PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export HEADASNOQUERY=1 HEADASPROMPT=/dev/null
# shellcheck disable=SC1091
export HEADAS="${HEADAS:-${HOME}/miniforge3/envs/henv/heasoft}"
source "${HEADAS}/headas-init.sh"
export CALDB="${CALDB:-$HOME/caldb}" CALDBCONFIG="${CALDBCONFIG:-$HOME/caldb/caldb.config}"
export CALDBALIAS="${CALDBALIAS:-$HOME/caldb/alias_config.fits}"

RA=284.6454165          # XMM source position (RA_OBJ / DEC_OBJ of the pn event lists)
DEC=-8.2374722
SRC_RADIUS=60           # arcsec
BKG_RADIUS=90
BKG_DDEC=0.0583         # deg: background centre 210" north of the source (same detector for an on-axis source)
OBSIDS=("$@")
[ $# -eq 0 ] && OBSIDS=(90501309002 90501309004)

for o in "${OBSIDS[@]}"; do
    IN="${PROJECT_ROOT}/data/${o}"
    OUT="${NUSTAR_WORK:-${HOME}/nustar_work}/${o}"
    FINAL="${PROJECT_ROOT}/products/${o}/nustar/spec"
    mkdir -p "${OUT}/pipe" "${OUT}/spec" "${FINAL}"
    cd "${OUT}"
    echo "=== ${o}: nupipeline"
    nupipeline indir="${IN}" steminputs="nu${o}" outdir="${OUT}/pipe" obsmode=SCIENCE \
        createexpomap=no clobber=yes > "${OUT}/pipe/nupipeline.log" 2>&1
    printf 'fk5\ncircle(%.7f,%.7f,%d")\n' "${RA}" "${DEC}" "${SRC_RADIUS}" > "${OUT}/spec/src.reg"
    BDEC=$(python3 -c "print(${DEC} + ${BKG_DDEC})")
    printf 'fk5\ncircle(%.7f,%.7f,%d")\n' "${RA}" "${BDEC}" "${BKG_RADIUS}" > "${OUT}/spec/bkg.reg"
    for m in A B; do
        echo "=== ${o}: nuproducts FPM${m}"
        nuproducts indir="${OUT}/pipe" instrument="FPM${m}" steminputs="nu${o}" outdir="${OUT}/spec" \
            srcregionfile="${OUT}/spec/src.reg" bkgregionfile="${OUT}/spec/bkg.reg" bkgextract=yes \
            imagefile=NONE lcfile=NONE bkglcfile=NONE runmkarf=yes runmkrmf=yes clobber=yes \
            > "${OUT}/spec/nuproducts_${m}.log" 2>&1
        SRC="${OUT}/spec/nu${o}${m}01_sr.pha"
        ftgrouppha infile="${SRC}" outfile="${OUT}/spec/nu${o}${m}01_sr_grp.pha" grouptype=opt \
            respfile="${OUT}/spec/nu${o}${m}01_sr.rmf" backfile="${OUT}/spec/nu${o}${m}01_bk.pha" clobber=yes
        for k in RESPFILE BACKFILE ANCRFILE; do fparkey "none" "${OUT}/spec/nu${o}${m}01_sr_grp.pha[1]" "${k}"; done
    done
    cp "${OUT}"/spec/*.reg "${OUT}"/spec/*.log "${OUT}"/spec/nu${o}?01_sr.pha "${OUT}"/spec/nu${o}?01_sr_grp.pha \
       "${OUT}"/spec/nu${o}?01_bk.pha "${OUT}"/spec/nu${o}?01_sr.rmf "${OUT}"/spec/nu${o}?01_sr.arf "${FINAL}/"
    cp "${OUT}/pipe/nupipeline.log" "${FINAL}/"
    echo "Done: ${FINAL} (pipeline products in ${OUT}/pipe)"
done
