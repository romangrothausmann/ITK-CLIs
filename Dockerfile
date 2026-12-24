################################################################################
# base system
################################################################################
FROM ubuntu:latest as system


################################################################################
# builder
################################################################################
FROM system as builder

RUN apt-get update && apt-get install -y --no-install-recommends \
    curl \
    git \
    ca-certificates `# essential for git over https` \
    cmake \
    build-essential

### ITK
RUN git clone https://github.com/InsightSoftwareConsortium/ITK.git && cd ITK && git checkout v5.4.6

RUN mkdir -p ITK_build && \
    cd ITK_build && \
    cmake \
    	  -DCMAKE_INSTALL_PREFIX=/opt/itk/ \
	  -DCMAKE_BUILD_TYPE=Release \
	  -DBUILD_SHARED_LIBS=ON \
	  -DBUILD_TESTING=OFF \
	  -DModule_ITKVtkGlue=OFF \
	  -DModule_ITKReview=ON \
	  -DModule_LabelErodeDilate=ON \
	  -DModule_MinimalPathExtraction=ON \
	  -DModule_ParabolicMorphology=ON \
	  -DModule_Thickness3D=ON \
	  -DModule_AnisotropicDiffusionLBR=ON \
	  -DModule_PolarTransform=ON \
	  -DModule_LesionSizingToolkit=OFF `# needs VTK (at least in ITK-5.4.3` \
	  -DModule_SCIFIO=ON `# for DM3 and other bioformats` \
	  -DModule_SplitComponents=ON \
	  -DModule_SuperPixel=ON \
	  ../ITK && \
    make -j"$(nproc)" && \
    make -j"$(nproc)" install


### ITK-CLIs
COPY . /code/

RUN mkdir -p /build/ && \
    cd /build/ && \
    cmake \
    	  -DCMAKE_INSTALL_PREFIX=/opt/ITK-CLIs/ \
	  -DCMAKE_PREFIX_PATH=/opt/itk/lib/cmake/ \
	  -DCMAKE_BUILD_TYPE=Release \
	  -DCMAKE_CXX_FLAGS="-Wno-format -Werror ${CMAKE_CXX_FLAGS}" \
	  /code/
RUN apt-get update && apt-get install -y --no-install-recommends \
    time
    
RUN cd /build/ && \
    /usr/bin/time -v make mask

################################################################################
# install
################################################################################
FROM system as install

RUN apt-get update && apt-get install -y --no-install-recommends \
    time

COPY --from=builder /opt/itk/ /opt/itk/
COPY --from=builder /opt/ITK-CLIs/ /opt/ITK-CLIs/

ENV PATH "/opt/ITK-CLIs/bin/:${PATH}"

WORKDIR /images

ENV USERNAME diUser
RUN useradd -m $USERNAME && \
    echo "$USERNAME:$USERNAME" | chpasswd && \
    usermod --shell /bin/bash $USERNAME

USER $USERNAME
