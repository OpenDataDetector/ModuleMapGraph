#!/usr/bin/bash

acts_version=46.0.0
sha256=6ce15e53be44737949cab9ffddd15cd40c06d6064bae8dc9a4d9db8c0fc7f8dc

# # Initial clean up
# if [ ! -f "v${acts_version}.tar.gz" ]; then    
#     echo "File v${acts_version}.tar.gz already exists. Removing existing file."
#     rm v${acts_version}.tar.gz    
# fi

# # Get the ACTS source code
# echo "Downloading v${acts_version}.tar.gz from GitHub releases..."
# wget https://github.com/acts-project/acts/archive/refs/tags/v${acts_version}.tar.gz
# echo "$sha256 v${acts_version}.tar.gz" | sha256sum --check --status

# if [ $? -ne 0 ]; then
#     echo "SHA256 checksum verification failed for ${acts_version}.tar.gz"
#     exit 1
# fi

# echo "Extracting ACTS ${acts_version} source code..."
# tar -xzf v${acts_version}.tar.gz
# rm v${acts_version}.tar.gz


# Compile ACTS with local MMG code
# it supposes that "source configure.sh nvcc"from MMg was already exectuted
echo "CMakeUserPresets.json acts-${acts_version}/"
cp CMakeUserPresets.json acts-${acts_version}/

cmake -B build_acts -S acts-${acts_version} --preset mmg-acts-integration
cmake --build build -j 16
#acts-a28f778b767fb8fcf9eba5675aecc71e28e30d50