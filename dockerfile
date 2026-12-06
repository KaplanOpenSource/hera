# Ubuntu 26.04 LTS with its native Python (3.14) -- issue #1125.
FROM ubuntu:26.04

# Set environment variables to avoid interactive prompts during package installation
ENV DEBIAN_FRONTEND=noninteractive

# Base tools, build deps for the few sdists, the system Python, GDAL and Node.
# 26.04 ships Node 22 and Python 3.14 itself, so no PPAs are needed any more.
RUN apt-get update && apt-get install -y \
    nano curl git build-essential iputils-ping \
    libcairo2-dev pkg-config libgirepository1.0-dev \
    python3 python3-venv python3-dev \
    libgdal-dev gdal-bin libglu1-mesa \
    nodejs npm \
 && apt-get clean && rm -rf /var/lib/apt/lists/*

# Install into an isolated venv: PEP 668 forbids pip into the system Python.
ENV VIRTUAL_ENV=/opt/venv
ENV PATH="/opt/venv/bin:${PATH}"
RUN python3 -m venv "$VIRTUAL_ENV" && \
    python -m pip install --no-cache-dir --upgrade pip setuptools wheel

# Set working directory and copy project files (exclude .venv, .git via .dockerignore)
WORKDIR /app
COPY requirements.txt requirements-minimal.txt scripts/minimal_requirements.py ./

# Which dependency set to install; requirements-minimal.txt builds much faster.
ARG REQUIREMENTS=requirements.txt

# Install Python dependencies, with every version taken from requirements.txt,
# then the GDAL binding built against the system libgdal (same recipe as
# `make install-deps`; numpy must already be present).
RUN python minimal_requirements.py requirements.txt "$REQUIREMENTS" > /tmp/req.txt && \
    python -m pip install --no-cache-dir -r /tmp/req.txt && \
    python -m pip install --no-cache-dir --no-build-isolation GDAL=="$(gdal-config --version)"

# ParaView for the OpenFOAM VTK pipeline: same recipe as `make install-paraview`.
# python3-paraview is built for the system Python against the system VTK, so the
# venv links those in and drops pip's vtk.  Re-running `pip install -r requirements.txt`
# in the image brings pip's vtk back over the links; repeat this step after it.
# paraview.servermanager puts the system dist-packages (as VTK sees it, via the
# /lib symlink) at the FRONT of sys.path unless it is already there, after which
# e.g. the system matplotlib shadows the venv's.  The .pth lists it at the end.
RUN apt-get update && apt-get install -y --no-install-recommends python3-paraview && \
    apt-get clean && rm -rf /var/lib/apt/lists/* && \
    python -m pip uninstall -y vtk && \
    SP="$(python -c "import sysconfig; print(sysconfig.get_paths()['purelib'])")" && \
    dpkg -L python3-paraview python3-vtk9 | grep -E '^/usr/lib/python3/dist-packages/[^/]+$' | sort -u | xargs -I{} ln -sf {} "$SP/" && \
    echo "//lib/python3/dist-packages" > "$SP/zz-system-dist-packages.pth" && \
    python -c "import paraview.simple"

# Disable the jupytext lab extension; it is built for JupyterLab 4.4+ and errors on 4.3.
# RUN mkdir -p "$VIRTUAL_ENV/share/jupyter/lab/settings" && \
#     printf '{"disabledExtensions": {"jupyterlab-jupytext": true}}\n' \
#       > "$VIRTUAL_ENV/share/jupyter/lab/settings/page_config.json"

ENV PATH="/app:/app/hera/bin:${PATH}"
ENV PYTHONPATH="/app:/app/hera/bin"

# The bind-mounted repo is owned by the host user, but the container runs as
# root. Mark it safe so git (used by jupyterlab-git) does not refuse to run.
RUN git config --system --add safe.directory '*'

# Default DB credentials — override at runtime via --env or .env file
ENV MONGO_HERA_USER=hera
ENV MONGO_HERA_PWD=heracles

# Create necessary folders and configuration file
RUN mkdir -p /root/.pyhera/log && \
    mkdir -p /root/mongo-db-datadir && \
    echo "{ \"root\": { \"dbIP\": \"127.0.0.1\", \"dbName\": \"olymp\", \"username\": \"${MONGO_HERA_USER}\", \"password\": \"${MONGO_HERA_PWD}\" } }" \
    > /root/.pyhera/config.json

# RUN echo 'mongod --fork --logpath /var/log/mongodb.log --dbpath /data/db' >> /root/.bashrc

# Normal user for compose; uid 1000 matches the host user who owns the data folders.
# Ubuntu 24.04+ images already own uid 1000 as "ubuntu", so drop it first.
RUN (userdel -r ubuntu 2>/dev/null || true) && \
    useradd -m -u 1000 -s /bin/bash hera && \
    mkdir -p /home/hera/.pyhera/log /client && \
    chown -R hera:hera /home/hera /client

# Package files first, so npm install reruns only when they change.
USER hera
COPY --chown=hera:hera ./ui/client/package.json ./ui/client/package-lock.json /client/
WORKDIR /client
RUN npm install
COPY --chown=hera:hera ./ui/client /client
RUN npm run build
USER root

WORKDIR /app

# Code goes in last, so a code change does not rerun apt, pip or npm.
COPY --chown=hera:hera . /app

EXPOSE 27017
EXPOSE 8000
EXPOSE 5678

CMD ["python", "ui/server/server.py"]

# run with  --add-host=host.docker.internal:host-gateway
