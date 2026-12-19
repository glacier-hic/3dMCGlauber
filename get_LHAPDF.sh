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
(
    cd LHAPDF-${version}/
    ./configure --prefix=`echo $LIBPATH` --disable-python
    # The libtool of LHAPDF 6.2.1 misreads conda-forge's GCC 14 (`g++ -v`): its postdeps end in
    # a bare "-L -L", and the last -L takes the crtendS.o that follows as a directory, so
    # libLHAPDF.so fails to link ("undefined reference to `__TMC_END__'"). Drop the bare -L;
    # nothing changes where they are absent (system GCC).
    sed -i.bak -E '/^postdeps=/ { s/ -L( -L)*"/"/; s/ -L -L / /g; }' libtool && rm -f libtool.bak
    make -j${num_of_cores}
    make install
)
rm -fr LHAPDF-${version}

echo "downloading pdfsets ... "
wget http://lhapdfsets.web.cern.ch/lhapdfsets/current/CT10nnlo.tar.gz -O- | tar xz -C $PWD/LHAPDF_Lib/share/LHAPDF
