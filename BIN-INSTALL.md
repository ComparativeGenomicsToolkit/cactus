# Installation of the Cactus binary distribution 

This describes the steps require to install the Cactus
pre-compile binary, static linked distribution.

## Extracting
If you have not already extract the distribution and cd into the cactus directory:
```
tar -xzf cactus-bin-v4.0.0.tar.gz
cd cactus-bin-v4.0.0
```

## Setup

To build a python virtualenv and activate, do the following steps. This requires Python version >= 3.9 (so Ubuntu 18.04 users should use `-p python3.9` below):
```
virtualenv -p python3 venv-cactus-v4.0.0
printf "export PATH=$(pwd)/bin:\$PATH\nexport PYTHONPATH=$(pwd)/lib:\$PYTHONPATH\nexport LD_LIBRARY_PATH=$(pwd)/lib:\$LD_LIBRARY_PATH\n" >> venv-cactus-v4.0.0/bin/activate
source venv-cactus-v4.0.0/bin/activate
python3 -m pip install -U setuptools pip wheel
python3 -m pip install -U .
python3 -m pip install -U -r ./toil-requirement.txt
```

Some tools required for `hal2assemblyHub.py`, `cactus-hal2chains`, `cactus-maf2bigmaf`,
`cactus-phast` and `--gpu` (`faToTwoBit`) are not included and must be downloaded separately.
They are `wigToBigWig faToTwoBit bedToBigBed bigBedToBed axtChain pslPosTarget bedSort
hgGcPercent mafToBigMaf hgLoadMafSummary hgLoadChain genePredSingleCover gff3ToGenePred
gtfToGenePred`.  More information can be found
[here](https://hgdownload.cse.ucsc.edu/admin/exe/).  Note that some may require
a license for commercial use.  Static binaries are not available, but the following command
should set them up successfully on many 64 bit Linux systems:
```
cd bin && for i in wigToBigWig faToTwoBit bedToBigBed bigBedToBed axtChain pslPosTarget bedSort hgGcPercent mafToBigMaf hgLoadMafSummary hgLoadChain genePredSingleCover gff3ToGenePred gtfToGenePred; do wget -q http://hgdownload.cse.ucsc.edu/admin/exe/linux.x86_64/${i}; chmod +x ${i}; done
```

## GPU

`bin/hspZ` is the GPU aligner that `cactus --gpu` runs in place of lastz's seeding (see
[GPU Acceleration](doc/progressive.md#gpu-acceleration)). It needs `faToTwoBit` (above), an NVIDIA GPU of the
Turing generation or later (T4, RTX 20xx, A10G, L4, A100...), and an NVIDIA driver from the 550 series or later.
Like `mash` and `panacus`, it is not fully static, which no CUDA program can be: it is linked to the driver's
`libcuda.so.1`, and so to the C library, which must be glibc 2.28 or later (RHEL 8, Debian 10, Ubuntu 20.04 or
later). KegAlign, the other GPU aligner, is only in the GPU-enabled Docker image.

hspZ is licensed under the GNU General Public License, version 3. Its license, and where the source it was built
from is, are in `lib/hspZ/`.

## Testing

To test Cactus, the following will run a tiny sumulated alignment.
```
cactus ./jobstore ./examples/evolverMammals.txt ./evolverMammals.hal
``
