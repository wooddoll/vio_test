# ROS2 Humble development/baseline image for vio_test.
#
# Ubuntu 22.04's libceres-dev is 2.0; the maintained VINS-Fusion ROS2 port
# (zinuok/VINS-Fusion-ROS2) uses ceres::Manifold (>= 2.1), so Ceres 2.2.0 is
# built from source below.
FROM ros:humble-ros-base-jammy

ARG DEBIAN_FRONTEND=noninteractive

# Build toolchain, baseline dependencies (VINS-Fusion, Basalt), ROS2 bag/image tooling.
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake ninja-build ccache git git-lfs gdb pkg-config \
        wget curl unzip ca-certificates sudo less vim \
        libeigen3-dev libgoogle-glog-dev libgflags-dev libatlas-base-dev \
        libsuitesparse-dev libboost-all-dev libopencv-dev \
        libtbb-dev libfmt-dev libglew-dev libepoxy-dev liblz4-dev libbz2-dev \
        python3-pip python3-dev python3-colcon-common-extensions python3-rosdep \
        ros-humble-cv-bridge ros-humble-image-transport \
        ros-humble-message-filters ros-humble-tf2-ros ros-humble-tf2-geometry-msgs \
        ros-humble-nav-msgs ros-humble-sensor-msgs ros-humble-geometry-msgs \
        ros-humble-rosbag2 ros-humble-rosbag2-storage-mcap \
        ros-humble-rosbag2-storage-default-plugins \
    && rm -rf /var/lib/apt/lists/*

# Ceres Solver 2.2.0 (Manifold API), installed to /usr/local.
ARG CERES_VERSION=2.2.0
RUN git clone --depth 1 --branch ${CERES_VERSION} https://github.com/ceres-solver/ceres-solver.git /tmp/ceres \
    && cmake -S /tmp/ceres -B /tmp/ceres/build -G Ninja \
        -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF -DBUILD_EXAMPLES=OFF \
        -DBUILD_BENCHMARKS=OFF -DBUILD_SHARED_LIBS=ON -DUSE_CUDA=OFF \
    && cmake --build /tmp/ceres/build -j3 \
    && cmake --install /tmp/ceres/build \
    && ldconfig && rm -rf /tmp/ceres

# Evaluation and bag conversion tools (no ROS needed for these).
#   evo     : ATE/RPE
#   rosbags : ROS1 bag <-> ROS2 bag <-> ASL conversion in pure Python
#   numpy<2 : Ubuntu 22.04's python3-opencv / cv_bridge are built against numpy 1.x
RUN pip3 install --no-cache-dir \
        "evo==1.31.*" "rosbags==0.10.*" "numpy<2" scipy pandas matplotlib pyyaml pillow

# Basalt (BSD-3) builds its dependencies through vcpkg and needs CMake >= 3.24.
# These are vcpkg's host tools plus the X11/GL/udev headers its ports
# (pangolin, glew, libusb for realsense2) expect from the system.
ARG CMAKE_VERSION=3.31.6
RUN curl -fsSL https://github.com/Kitware/CMake/releases/download/v${CMAKE_VERSION}/cmake-${CMAKE_VERSION}-linux-x86_64.tar.gz \
        | tar -xz -C /opt \
    && mv /opt/cmake-${CMAKE_VERSION}-linux-x86_64 /opt/cmake
ENV PATH=/opt/cmake/bin:${PATH}
RUN apt-get update && apt-get install -y --no-install-recommends \
        zip tar autoconf autoconf-archive automake libtool bison flex nasm \
        python3-venv python3-jinja2 gfortran \
        libx11-dev libxext-dev libxi-dev libxtst-dev libxrandr-dev libxinerama-dev \
        libxcursor-dev libxxf86vm-dev libxkbcommon-dev libwayland-dev wayland-protocols \
        libgl1-mesa-dev libglu1-mesa-dev libegl1-mesa-dev libudev-dev linux-libc-dev \
    && rm -rf /var/lib/apt/lists/*

# Non-root user matching the host UID/GID so files written to bind mounts
# are owned by the host user.
ARG USERNAME=dev
ARG USER_UID=1000
ARG USER_GID=1000
RUN groupadd --gid ${USER_GID} ${USERNAME} \
    && useradd --uid ${USER_UID} --gid ${USER_GID} -m -s /bin/bash ${USERNAME} \
    && echo "${USERNAME} ALL=(ALL) NOPASSWD:ALL" > /etc/sudoers.d/${USERNAME} \
    && chmod 0440 /etc/sudoers.d/${USERNAME}

USER ${USERNAME}
ENV CCACHE_DIR=/home/${USERNAME}/.ccache
# Keep vcpkg's binary cache on the /ws bind mount so it survives --rm containers.
ENV VCPKG_DEFAULT_BINARY_CACHE=/ws/.vcpkg-cache
RUN echo "source /opt/ros/humble/setup.bash" >> ~/.bashrc \
    && echo '[ -f /ws/install/setup.bash ] && source /ws/install/setup.bash' >> ~/.bashrc \
    && mkdir -p ${CCACHE_DIR}

WORKDIR /ws
CMD ["bash"]
