#!/bin/bash
#
# SCRIPT: 03b_extract_rgs_time_spectra.sh
#
# DESCRIPTION:
# Extracts multiple TIME-FILTERED RGS spectra using the robust 
# 'entrystage=3:filter' method.
#
# Automatically groups the spectra after extraction using 'ftgrouppha'.
#
################################################################################

# --- CONFIGURATION ---

# 1. INTERVALS -- time selections come from GTI files written by scripts/make_interval_gtis.py
#    (products/<obsid>/gti/<name>_tt.fits: spacecraft TT, matching the non-barycentred RGS
#    event lists; the pn uses the *_tdb.fits twins, so both instruments see the same times).
#    The flux states go to rgs/flux_resolved/{LowFlux,HighFlux} (names the analysis tools expect).
#    Replaces 04b_extract_rgs_flux_resolved.sh and the hand-typed TIME expressions, which were
#    applied in barycentric time to TT event lists (~75-81 s offset). See docs/phase_a_results.md.
# Override with e.g. RGS_INTERVALS="Full" (space-separated) for observations without interval GTIs.
read -r -a INTERVALS <<< "${RGS_INTERVALS:-Full Persistent Shallow Dipping Eclipse Dipping_LowFlux Dipping_HighFlux}"
GTI_DIR="${PROJECT_ROOT}/products/${OBSID}/gti"

# 2. GROUPING SETTINGS
# Options: "opt" (Kaastra optimal binning) OR optmin OR "min" (Minimum counts)
GROUP_TYPE="opt"
MIN_COUNTS=20     # Only used if GROUP_TYPE not "opt"

# --- END CONFIGURATION ---

if [ -z "${PROJECT_ROOT}" ] || [ -z "${OBSID}" ]; then
    echo "ERROR: Environment variables PROJECT_ROOT or OBSID are not set."
    exit 1
fi

export DATA_DIR="${PROJECT_ROOT}/data/${OBSID}"
export RGS_DIR="${PROJECT_ROOT}/products/${OBSID}/rgs"
export SPEC_DIR="${RGS_DIR}/time_intervals"

mkdir -p "${SPEC_DIR}"

# --- SETUP SAS ---
export SAS_CCF="${DATA_DIR}/ccf.cif"
export SAS_ODF=$(find "${DATA_DIR}" -maxdepth 1 -name "*SUM.SAS" | head -n 1)

set -e

# --- FUNCTION: Rename Products ---
rename_products() {
    local suffix="$1"
    # Helper to rename complex SAS files to simple names
    find . -name "*R1*SRSPEC1*.FIT" -exec mv {} "rgs1_src_o1_${suffix}.fits" \; 2>/dev/null
    find . -name "*R1*BGSPEC1*.FIT" -exec mv {} "rgs1_bkg_o1_${suffix}.fits" \; 2>/dev/null
    find . -name "*R1*RSPMAT1*.FIT" -exec mv {} "rgs1_o1_${suffix}.rmf" \; 2>/dev/null
    
    find . -name "*R1*SRSPEC2*.FIT" -exec mv {} "rgs1_src_o2_${suffix}.fits" \; 2>/dev/null
    find . -name "*R1*BGSPEC2*.FIT" -exec mv {} "rgs1_bkg_o2_${suffix}.fits" \; 2>/dev/null
    find . -name "*R1*RSPMAT2*.FIT" -exec mv {} "rgs1_o2_${suffix}.rmf" \; 2>/dev/null

    find . -name "*R2*SRSPEC1*.FIT" -exec mv {} "rgs2_src_o1_${suffix}.fits" \; 2>/dev/null
    find . -name "*R2*BGSPEC1*.FIT" -exec mv {} "rgs2_bkg_o1_${suffix}.fits" \; 2>/dev/null
    find . -name "*R2*RSPMAT1*.FIT" -exec mv {} "rgs2_o1_${suffix}.rmf" \; 2>/dev/null
    
    find . -name "*R2*SRSPEC2*.FIT" -exec mv {} "rgs2_src_o2_${suffix}.fits" \; 2>/dev/null
    find . -name "*R2*BGSPEC2*.FIT" -exec mv {} "rgs2_bkg_o2_${suffix}.fits" \; 2>/dev/null
    find . -name "*R2*RSPMAT2*.FIT" -exec mv {} "rgs2_o2_${suffix}.rmf" \; 2>/dev/null
}

# --- FUNCTION: Perform Grouping  ---
perform_grouping() {
    local suffix="$1"
    echo "--- Grouping Spectra (Type: ${GROUP_TYPE}) ---"

    # Iterate over standard RGS output keys
    for inst in rgs1 rgs2; do
        for order in o1 o2; do
            # Construct standard filenames based on rename_products
            local src="${inst}_src_${order}_${suffix}.fits"
            local bkg="${inst}_bkg_${order}_${suffix}.fits"
            local rmf="${inst}_${order}_${suffix}.rmf"
            local out="${inst}_src_${order}_${suffix}_grp.pha"

            if [ -f "$src" ]; then
                echo "  Grouping: $src -> $(basename $out)"
                
                # Check for RMF/BKG existence to avoid ftool errors
                local rmf_arg=""
                local bkg_arg=""
                
                if [ -f "$rmf" ]; then rmf_arg="respfile=$rmf"; fi
                if [ -f "$bkg" ]; then bkg_arg="backfile=$bkg"; fi

                if [ "$GROUP_TYPE" == "opt" ]; then
                    # Kaastra Optimal Binning
                    ftgrouppha infile="$src" \
                               outfile="$out" \
                               grouptype="opt" \
                               $rmf_arg \
                               $bkg_arg \
                               clobber=yes
                elif [ "$GROUP_TYPE" == "optmin" ]; then
                    # Kaastra Optimal Binning with Minimum Counts
                    ftgrouppha infile="$src" \
                               outfile="$out" \
                               grouptype="optmin" \
                               groupscale="$MIN_COUNTS" \
                               $rmf_arg \
                               $bkg_arg \
                               clobber=yes
                else
                    # Minimum Counts Grouping
                    ftgrouppha infile="$src" \
                               outfile="$out" \
                               grouptype="min" \
                               groupscale="$MIN_COUNTS" \
                               $rmf_arg \
                               $bkg_arg \
                               clobber=yes
                fi
            fi
        done
    done
}

# --- FUNCTION: Extract Interval ---
extract_interval() {
    local name="$1"
    local gti_file=""
    [ "${name}" != "Full" ] && gti_file="${GTI_DIR}/${name}_tt.fits"

    local work_dir="${SPEC_DIR}/${name}"
    local suffix="${name}"
    case "${name}" in
        Dipping_LowFlux)  work_dir="${RGS_DIR}/flux_resolved/LowFlux";  suffix="LowFlux" ;;
        Dipping_HighFlux) work_dir="${RGS_DIR}/flux_resolved/HighFlux"; suffix="HighFlux" ;;
    esac

    echo ""
    echo "=========================================================="
    echo "Processing: ${name}"
    echo "=========================================================="

    mkdir -p "${work_dir}"
    cd "${work_dir}" || return

    for inst in 1 2; do
        local evenli_file=$(find ${RGS_DIR} -maxdepth 1 -name "*R${inst}*EVENLI*.FIT" | head -n 1)
        local srcli_file=$(find ${RGS_DIR} -maxdepth 1 -name "*R${inst}*SRCLI*.FIT" | head -n 1)
        local merged_file=$(find ${RGS_DIR} -maxdepth 1 -name "*R${inst}*merged*.FIT" | head -n 1)

        if [ -z "${evenli_file}" ] || [ -z "${srcli_file}" ] || [ -z "${merged_file}" ]; then
            echo "Skipping RGS${inst} for ${name} (missing input files)."
            continue
        fi

        # ---  Extract the exact Exposure ID (e.g., R1S004) ---
        local evenli_base=$(basename "${evenli_file}")
        local inst_exp_id=$(echo "${evenli_base}" | grep -o "R[12][SU][0-9]\{3\}")

        mkdir -p "rgs${inst}_tmp"
        cd "rgs${inst}_tmp" || continue

        # 1. COPY INPUTS FOR THIS SPECIFIC INSTRUMENT
        cp -f "${evenli_file}" .
        cp -f "${srcli_file}" .
        cp -f "${merged_file}" .

        # 2. ASSEMBLE GTIs FOR THIS SPECIFIC INSTRUMENT
        local inst_gtis=""

        # 2a. Flare GTI
        if [ -f "${RGS_DIR}/gti_rgs${inst}.fits" ]; then
            cp -f "${RGS_DIR}/gti_rgs${inst}.fits" .
            inst_gtis="gti_rgs${inst}.fits"
        fi

        # 2b. Time Interval GTI (shared with pn, TT version)
        if [ -n "${gti_file}" ]; then
            cp -f "${gti_file}" "gti_time_r${inst}.fits"
            if [ -n "${inst_gtis}" ]; then
                inst_gtis="${inst_gtis} gti_time_r${inst}.fits"
            else
                inst_gtis="gti_time_r${inst}.fits"
            fi
        fi

        echo "Running rgsproc for RGS${inst} (${inst_exp_id}) with GTIs: ${inst_gtis:-None}"

        # 3. RUN RGSPROC (Now locked to the specific exposure ID)
        # bkgcorrect=no: keep TOTAL (Poisson) source spectra; the background goes in BGSPEC and is
        # handled by the fit. bkgcorrect=yes (used until 2026-11) wrote NET spectra with negative
        # counts -- invalid for C-stat and subtracted twice when BGSPEC was also loaded.
        rgsproc orders='1 2' \
                bkgcorrect=no \
                xpsfexcl=99 \
                auxgtitables="${inst_gtis}" \
                withinstexpids=yes \
                instexpids="${inst_exp_id}" \
                entrystage=3:filter \
                finalstage=5:fluxing > "rgsproc_${name}_rgs${inst}.log" 2>&1

        # 4. MOVE OUTPUTS UP AND CLEANUP
        mv -f *FIT ../ 2>/dev/null || true
        mv -f *.log ../ 2>/dev/null || true

        cd ..
        rm -rf "rgs${inst}_tmp"
    done

    # 5. RENAME OUTPUTS
    rename_products "${suffix}"

    # 6. GROUP SPECTRA
    perform_grouping "${suffix}"

    # 7. CLEANUP
    rm -f *EVENLI*.FIT *SRCLI*.FIT *merged*.FIT
    
    cd "${SPEC_DIR}" || return
}

# --- MAIN EXECUTION ---

# 1. Locate Flare GTIs (Global)
FLARE_GTIS=""
[ -f "${RGS_DIR}/gti_rgs1.fits" ] && FLARE_GTIS="${FLARE_GTIS} ${RGS_DIR}/gti_rgs1.fits"
[ -f "${RGS_DIR}/gti_rgs2.fits" ] && FLARE_GTIS="${FLARE_GTIS} ${RGS_DIR}/gti_rgs2.fits"

echo "Flare GTIs found: ${FLARE_GTIS}"

# 2. Check GTIs, archive old products (moved, not deleted), loop over intervals
for name in "${INTERVALS[@]}"; do
    if [ "${name}" != "Full" ] && [ ! -f "${GTI_DIR}/${name}_tt.fits" ]; then
        echo "ERROR: ${GTI_DIR}/${name}_tt.fits missing. Run: python scripts/make_interval_gtis.py"
        exit 1
    fi
done
STAMP=$(date +%Y%m%d_%H%M%S)
for d in "${SPEC_DIR}" "${RGS_DIR}/flux_resolved"; do
    if [ -d "${d}" ] && [ -n "$(ls -A "${d}")" ]; then
        echo "Moving existing ${d} -> ${d}_superseded_${STAMP}"
        mv "${d}" "${d}_superseded_${STAMP}"
    fi
done
mkdir -p "${SPEC_DIR}" "${RGS_DIR}/flux_resolved"

for NAME in "${INTERVALS[@]}"; do
    extract_interval "${NAME}"
done

echo "=========================================================="
echo "Extraction and Grouping Complete. Results in: ${SPEC_DIR}"
echo "=========================================================="
