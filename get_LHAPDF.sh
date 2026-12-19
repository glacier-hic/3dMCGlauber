#!/usr/bin/env bash

num_of_cores=$1
if [ -z "$num_of_cores" ]
then
    num_of_cores=4
fi

version="6.2.1"
echo "Building LHAPDF ${version} ... "
tar -xf utilities/LHAPDF-${version}.tar.gz
LIBPATH=`echo $PWD/LHAPDF_Lib`
# Apple Silicon in a conda environment: conda-forge's clang activation exports
# build_alias=host_alias=arm64-apple-darwin20.0.0, which autoconf takes and LHAPDF 6.2.1's
# config.sub (2016) rejects ("machine `arm64-apple' not recognized"); name the machine as it knows
# it.  Elsewhere configure guesses as before.
triple=""
if [ "$(uname -s)" = Darwin ] && [ "$(uname -m)" = arm64 ]; then
    triple="--build=aarch64-apple-darwin --host=aarch64-apple-darwin"
fi
(
    set -e    # stop at the first failing step, not at a confusing later one
    cd LHAPDF-${version}/
    ./configure --prefix=`echo $LIBPATH` --disable-python $triple
    # The libtool of LHAPDF 6.2.1 misreads conda-forge's GCC 14 (`g++ -v`): its postdeps end in
    # a bare "-L -L", and the last -L takes the crtendS.o that follows as a directory, so
    # libLHAPDF.so fails to link ("undefined reference to `__TMC_END__'"). Drop the bare -L;
    # nothing changes where they are absent (system GCC).
    sed -i.bak -E '/^postdeps=/ { s/ -L( -L)*"/"/; s/ -L -L / /g; }' libtool && rm -f libtool.bak
    make -j${num_of_cores}
    make install
) || { echo "get_LHAPDF.sh: building LHAPDF ${version} failed" >&2; exit 1; }
rm -fr LHAPDF-${version}

echo "downloading pdfsets ... "
# wget where it is installed, else curl (macOS has curl, not wget)
set -o pipefail
url=http://lhapdfsets.web.cern.ch/lhapdfsets/current/CT10nnlo.tar.gz
if command -v wget > /dev/null; then
    wget $url -O- | tar xz -C $PWD/LHAPDF_Lib/share/LHAPDF
else
    curl -fsSL $url | tar xz -C $PWD/LHAPDF_Lib/share/LHAPDF
fi || { echo "get_LHAPDF.sh: downloading CT10nnlo failed" >&2; exit 1; }
