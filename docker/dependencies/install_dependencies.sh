#!/usr/bin/env bash
# Install the pinned third-party dependencies of the pipeline into a folder,
# in the layout the README describes:
#   bash install_dependencies.sh <target folder> [component ...]
# Components (default: all, in this order):
#   fieldtrip spm12 cat12 iso2mesh andys_tools hartmut nifti_tools weighted_spharm
# An archive placed in ./downloads next to this script (e.g. cat12_r2159.zip)
# is used instead of its download.
# ATRA is not installed: its licence has to be accepted at nitrc.org.
set -euo pipefail

target=${1:?usage: install_dependencies.sh <target folder> [component ...]}
shift
components=("$@")
if [[ ${#components[@]} -eq 0 ]]; then
    components=(fieldtrip spm12 cat12 iso2mesh andys_tools hartmut nifti_tools weighted_spharm)
fi
archives=$(cd "$(dirname "$0")" && pwd)/downloads

FIELDTRIP_COMMIT=2e14f7291090b19568827799096daec7dfb99de8   # tag 20260812
ISO2MESH_COMMIT=4a0ca5b65d5d292b83b40fd0fdcb742625e573a6    # v1.9.8-94
HARTMUT_COMMIT=5afbc3ca2776023a26720fd27339cb238cbf62f3     # after v1.1
CAT12_RELEASE=r2159                                         # CAT12.8.2

clone_commit() {
    local url=$1 folder=$2 commit=$3 attempt
    rm -rf "$folder"
    git init -q "$folder"
    for attempt in 1 2 3 4 5; do
        echo "fetching $url $commit (attempt $attempt)"
        if git -C "$folder" fetch -q --depth 1 "$url" "$commit"; then
            git -C "$folder" checkout -q FETCH_HEAD
            rm -rf "$folder/.git"
            return 0
        fi
        sleep 10
    done
    echo "could not fetch $url" >&2
    return 1
}

download() {
    local file=$1 url
    shift
    if [[ -f $archives/$(basename "$file") ]]; then
        echo "using $archives/$(basename "$file")"
        cp "$archives/$(basename "$file")" "$file"
        return 0
    fi
    for url in "$@"; do
        echo "downloading $url"
        if wget -nv --tries=5 --waitretry=10 --timeout=60 -O "$file" "$url"; then
            return 0
        fi
    done
    echo "could not download $file" >&2
    return 1
}

install_fieldtrip() {
    clone_commit https://github.com/fieldtrip/fieldtrip.git fieldtrip "$FIELDTRIP_COMMIT"
    # FieldTrip's compat folders for old MATLAB releases shadow builtins and break SPM12
    find fieldtrip/compat -mindepth 1 -maxdepth 1 -type d -name 'matlablt*' -exec rm -rf {} +
}

install_spm12() {
    # SPM12 r7771 replaces the trimmed copy that FieldTrip ships
    download spm12.zip https://www.fil.ion.ucl.ac.uk/spm/download/restricted/eldorado/spm12.zip
    rm -rf fieldtrip/external/spm12
    unzip -q spm12.zip -d fieldtrip/external/
    rm spm12.zip
    find fieldtrip/external/spm12/external/fieldtrip/compat \
        -mindepth 1 -maxdepth 1 -type d -name 'matlablt*' -exec rm -rf {} +
}

install_cat12() {
    download "cat12_${CAT12_RELEASE}.zip" \
        "https://www.neuro.uni-jena.de/cat12/cat12_${CAT12_RELEASE}.zip" \
        "http://www.neuro.uni-jena.de/cat12/cat12_${CAT12_RELEASE}.zip"
    rm -rf fieldtrip/external/spm12/toolbox/cat12
    mkdir -p fieldtrip/external/spm12/toolbox
    unzip -q "cat12_${CAT12_RELEASE}.zip" -d fieldtrip/external/spm12/toolbox/
    rm "cat12_${CAT12_RELEASE}.zip"
    grep -q "Version ${CAT12_RELEASE#r} " fieldtrip/external/spm12/toolbox/cat12/Contents.m
}

install_iso2mesh() {
    clone_commit https://github.com/fangq/iso2mesh.git iso2mesh "$ISO2MESH_COMMIT"
}

install_andys_tools() {
    # Andy's tools, changed to store the nonlinear warp of the segmentation
    download Huang_et_al_2013.zip https://www.parralab.org/segment/Huang_et_al_2013.zip
    rm -rf Huang_et_al_2013
    unzip -q Huang_et_al_2013.zip -d Huang_et_al_2013
    rm Huang_et_al_2013.zip
    sed -i 's/warp\.write = \[0 0\]/warp\.write = \[1 1\]/' Huang_et_al_2013/start_seg.m
    grep -q 'warp\.write = \[1 1\]' Huang_et_al_2013/start_seg.m
}

install_hartmut() {
    clone_commit https://github.com/harmening/hartmut.git HArtMuT "$HARTMUT_COMMIT"
}

install_nifti_tools() {
    download nifti_tools.zip \
        "https://www.mathworks.com/matlabcentral/mlc-downloads/downloads/submissions/8797/versions/28/download/zip"
    rm -rf NIfTI_20140122
    unzip -q nifti_tools.zip -d NIfTI_20140122
    rm nifti_tools.zip
    test -f NIfTI_20140122/load_untouch_nii.m
}

install_weighted_spharm() {
    mkdir -p weighted-SPHARM
    download weighted-SPHARM/SPHARMsmooth2.m \
        https://pages.stat.wisc.edu/~mchung/research/amygdala/SPHARMsmooth2.m
    download weighted-SPHARM/SPHARMvectorize.m \
        https://pages.stat.wisc.edu/~mchung/softwares/weighted-SPHARM/SPHARMvectorize.m
}

declare -A installed_folder=(
    [fieldtrip]=fieldtrip
    [spm12]=fieldtrip/external/spm12
    [cat12]=fieldtrip/external/spm12/toolbox/cat12
    [iso2mesh]=iso2mesh
    [andys_tools]=Huang_et_al_2013
    [hartmut]=HArtMuT
    [nifti_tools]=NIfTI_20140122
    [weighted_spharm]=weighted-SPHARM
)

mkdir -p "$target"
cd "$target"
for component in "${components[@]}"; do
    "install_$component"
    chmod -R a+rX "${installed_folder[$component]}"
done
