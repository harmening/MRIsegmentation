# syntax=docker/dockerfile:1.7
###############################################################################
# MRIsegmentation container images
#
# Two targets share one set of pinned dependencies (docker/dependencies/install_dependencies.sh):
#
#   matlab   MATLAB with the pipeline. Needs a MATLAB licence at run time.
#              docker build --target matlab -t mrisegmentation-matlab .
#   runtime  The compiled pipeline on the free MATLAB Runtime, no licence
#            needed (default target).
#              docker build -t mrisegmentation .
#
# The runtime target packages ./build/standalone, which the matlab image writes:
#   docker run --rm -e MLM_LICENSE_FILE=27000@server \
#       -v "$PWD":/MRIsegmentation -e MRISEG_CODE=/MRIsegmentation \
#       mrisegmentation-matlab \
#       mriseg "compile_standalone('/MRIsegmentation/build/standalone')"
#
# Run one statement of the pipeline in either image:
#   docker run --rm -v /data:/data mrisegmentation \
#       mriseg "start_segmentation_cedalion('/data/sub01/T1.nii')"
#
# ATRA (optional ACPC alignment) is not part of the images, because its licence
# has to be accepted at nitrc.org. Run the pipeline with do_preprocessing = false.
###############################################################################

ARG MATLAB_RELEASE=R2024b
ARG MATLAB_RELEASE_TAG=r2024b

# --- pinned third-party dependencies -----------------------------------------
FROM ubuntu:22.04 AS dependencies

RUN apt-get update && \
    apt-get install -y --no-install-recommends ca-certificates git unzip wget && \
    rm -rf /var/lib/apt/lists/*

# One layer per dependency, so that a failed download only repeats its own step.
ARG INSTALL="bash /tmp/dependencies/install_dependencies.sh /opt/MRIsegmentation"
RUN --mount=type=bind,source=docker/dependencies,target=/tmp/dependencies ${INSTALL} fieldtrip
RUN --mount=type=bind,source=docker/dependencies,target=/tmp/dependencies ${INSTALL} spm12
RUN --mount=type=bind,source=docker/dependencies,target=/tmp/dependencies ${INSTALL} cat12
RUN --mount=type=bind,source=docker/dependencies,target=/tmp/dependencies ${INSTALL} iso2mesh
RUN --mount=type=bind,source=docker/dependencies,target=/tmp/dependencies ${INSTALL} andys_tools
RUN --mount=type=bind,source=docker/dependencies,target=/tmp/dependencies ${INSTALL} hartmut
RUN --mount=type=bind,source=docker/dependencies,target=/tmp/dependencies ${INSTALL} nifti_tools
RUN --mount=type=bind,source=docker/dependencies,target=/tmp/dependencies ${INSTALL} weighted_spharm

# --- MATLAB image -------------------------------------------------------------
FROM mathworks/matlab:${MATLAB_RELEASE_TAG} AS matlab

ARG MATLAB_RELEASE
ARG MATLAB_TOOLBOXES="Image_Processing_Toolbox Statistics_and_Machine_Learning_Toolbox Signal_Processing_Toolbox Optimization_Toolbox MATLAB_Compiler"

LABEL org.opencontainers.image.title="MRIsegmentation (MATLAB)" \
      org.opencontainers.image.source="https://github.com/harmening/MRIsegmentation"

USER root
ENV DEBIAN_FRONTEND=noninteractive \
    MATLAB_INSTALL_LOCATION=/opt/matlab/${MATLAB_RELEASE} \
    MRISEG_HOME=/opt/MRIsegmentation \
    MATLAB_SHELL=/bin/bash
ENV PATH=${MATLAB_INSTALL_LOCATION}/bin:${PATH}

RUN apt-get update && \
    apt-get install -y --no-install-recommends ca-certificates libblas3 liblapack3 unzip wget xvfb && \
    rm -rf /var/lib/apt/lists/*

RUN wget -q https://www.mathworks.com/mpm/glnxa64/mpm && \
    chmod +x mpm && \
    { ./mpm install \
          --release=${MATLAB_RELEASE} \
          --destination=${MATLAB_INSTALL_LOCATION} \
          --products ${MATLAB_TOOLBOXES} \
      || { cat /tmp/mathworks_root.log; exit 1; }; } && \
    rm -f mpm /tmp/mathworks_root.log

COPY --from=dependencies --chown=matlab:matlab /opt/MRIsegmentation ${MRISEG_HOME}
COPY --chown=matlab:matlab MRIsegmentation ${MRISEG_HOME}/MRIsegmentation
COPY --chown=matlab:matlab Schaefer2018_Parcellations ${MRISEG_HOME}/Schaefer2018_Parcellations
COPY --chown=matlab:matlab fieldtrip_mni_templates ${MRISEG_HOME}/fieldtrip_mni_templates
COPY --chown=matlab:matlab start_segmentation.m start_segmentation_cedalion.m ${MRISEG_HOME}/
COPY --chown=matlab:matlab docker/*.m ${MRISEG_HOME}/docker/
COPY --chmod=755 docker/mriseg /usr/local/bin/mriseg

USER matlab
WORKDIR /data

# The MathWorks base image starts MATLAB through its licence wrapper. Reset it,
# so that the container runs the given command.
ENTRYPOINT []
CMD ["/bin/bash"]

# --- licence-free image on the MATLAB Runtime ---------------------------------
FROM containers.mathworks.com/matlab-runtime:${MATLAB_RELEASE_TAG} AS runtime

ARG MATLAB_RELEASE

LABEL org.opencontainers.image.title="MRIsegmentation" \
      org.opencontainers.image.description="MRI segmentation pipeline (SPM12, CAT12, FieldTrip, iso2mesh) for FEM/BEM head models" \
      org.opencontainers.image.source="https://github.com/harmening/MRIsegmentation"

USER root
ENV AGREE_TO_MATLAB_RUNTIME_LICENSE=yes \
    MATLAB_RUNTIME_ROOT=/opt/matlabruntime/${MATLAB_RELEASE} \
    MRISEG_HOME=/opt/MRIsegmentation

RUN apt-get update && \
    apt-get install -y --no-install-recommends libblas3 liblapack3 && \
    rm -rf /var/lib/apt/lists/*

COPY --from=dependencies /opt/MRIsegmentation ${MRISEG_HOME}
COPY MRIsegmentation ${MRISEG_HOME}/MRIsegmentation
COPY Schaefer2018_Parcellations ${MRISEG_HOME}/Schaefer2018_Parcellations
COPY fieldtrip_mni_templates ${MRISEG_HOME}/fieldtrip_mni_templates
COPY build/standalone ${MRISEG_HOME}/standalone
COPY --chmod=755 docker/mriseg /usr/local/bin/mriseg

WORKDIR /data
ENTRYPOINT []
CMD ["mriseg", "--help"]
