#!/usr/bin/bash
nproc=${1:-16}

acts_version=46.0.0
sha256=6ce15e53be44737949cab9ffddd15cd40c06d6064bae8dc9a4d9db8c0fc7f8dc

# Initial clean up
if [ ! -f "v${acts_version}.tar.gz" ]; then    
    echo "File v${acts_version}.tar.gz already exists. Removing existing file."
    rm v${acts_version}.tar.gz    
fi

# Get the ACTS source code
echo "Downloading v${acts_version}.tar.gz from GitHub releases..."
wget https://github.com/acts-project/acts/archive/refs/tags/v${acts_version}.tar.gz
echo "$sha256 v${acts_version}.tar.gz" | sha256sum --check --status

if [ $? -ne 0 ]; then
    echo "SHA256 checksum verification failed for ${acts_version}.tar.gz"
    exit 1
fi

echo "Extracting ACTS ${acts_version} source code..."
tar -xzf v${acts_version}.tar.gz
rm v${acts_version}.tar.gz


# Compile ACTS with local MMG code
# it supposes that "source configure.sh nvcc el9 108" from MMG was already exectuted
echo "CMakeUserPresets.json acts-${acts_version}/"
cp ${MMG_path}/CI/acts_integration/CMakeUserPresets.json acts-${acts_version}/

cmake -B build_acts -S acts-${acts_version} --preset mmg-acts-integration
cmake --build build_acts -j ${nproc}

source build_acts/this_acts_withdeps.sh
