#!/usr/bin/env bash
# Install the pinned third-party dependencies of the pipeline into a folder,
# in the layout the README describes:
#   bash install_dependencies.sh <target folder> [component ...]
# Components (default: all, in this order):
#   fieldtrip spm12 cat12 iso2mesh andys_tools hartmut nifti_tools weighted_spharm
# ATRA is not installed: its licence has to be accepted at nitrc.org.
set -euo pipefail

target=${1:?usage: install_dependencies.sh <target folder> [component ...]}
shift
components=("$@")
if [[ ${#components[@]} -eq 0 ]]; then
    components=(fieldtrip spm12 cat12 iso2mesh andys_tools hartmut nifti_tools weighted_spharm)
fi

FIELDTRIP_COMMIT=2e14f7291090b19568827799096daec7dfb99de8   # tag 20260812
ISO2MESH_COMMIT=4a0ca5b65d5d292b83b40fd0fdcb742625e573a6    # v1.9.8-94
HARTMUT_COMMIT=5afbc3ca2776023a26720fd27339cb238cbf62f3     # after v1.1
CAT12_RELEASE=r2159                                         # CAT12.8.2
CAT12_COMMIT=ad817d1c4eadf40908f6628078c3ff9bcd739aed       # r2160, Contents.m still says r2159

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
    # SPM12's own FieldTrip copy would replace the pinned FieldTrip in the compiled pipeline
    rm -rf fieldtrip/external/spm12/external/fieldtrip
}

install_cat12() {
    local cat12=fieldtrip/external/spm12/toolbox/cat12
    clone_commit https://github.com/ChristianGaser/cat12.git "$cat12" "$CAT12_COMMIT"
    # folders that CAT's released archives do not contain
    (cd "$cat12" && rm -rf .github atlases_surfaces_not_distributed batches \
        check_pipeline development internal templates_animals \
        templates_animals_surfaces templates_external \
        templates_MNI152NLin2009cAsym_1mm templates_MNI152NLin2009cSym \
        templates_volumes_not_distributed templates_volumes_old)
    grep -q "Version ${CAT12_RELEASE#r} " "$cat12/Contents.m"
    # same batch options and defaults in the compiled pipeline as in MATLAB
    sed -i '/^if isdeployed, cat\.extopts\.expertgui = 1; end/d' "$cat12/cat_defaults.m"
    sed -i '/^if isdeployed, expert = 1; end/d' "$cat12/tbx_cfg_cat.m"
    if grep -q 'isdeployed.*expert' "$cat12/cat_defaults.m" "$cat12/tbx_cfg_cat.m"; then
        echo "CAT12 still switches to expert mode when deployed" >&2
        return 1
    fi
}

install_iso2mesh() {
    clone_commit https://github.com/fangq/iso2mesh.git iso2mesh "$ISO2MESH_COMMIT"
    # stop when cgalmesh fails, e.g. killed for lack of memory
    sed -i "s/^system(cmd);\$/if system(cmd) ~= 0, error('cgalmesh failed: %s', cmd); end/" iso2mesh/cgalv2m.m
    grep -q "^if system(cmd) ~= 0, error('cgalmesh failed: %s', cmd); end\$" iso2mesh/cgalv2m.m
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
    # size() drops the subject dimension of a single subject
    sed -i 's/^subject=s(3);/subject=size(fourier_coeff.x,3);/' weighted-SPHARM/SPHARMvectorize.m
    grep -q '^subject=size(fourier_coeff.x,3);' weighted-SPHARM/SPHARMvectorize.m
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
