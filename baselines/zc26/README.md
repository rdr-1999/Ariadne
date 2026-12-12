# Baseline: ZC26 on our machine

Section 9 compares Ariadne with the OPPRF-based protocol of Zhang et al. ("Breaking the Curse of Dimensionality: Fuzzy PSI without O((log δ)^d) Overhead", ACM CCS 2026; ZC26 below). Most of its numbers come from ZC26's Table 2. For N = M = 2^12 in the plane we also ran ZC26's public code on the machine behind our numbers (Tables 4 and 5, rows "our machine"). This folder holds what reproduces those runs. We do not redistribute ZC26's code; it is at https://github.com/RWC-Lab/SK-Apart-FPSI.

## Versions used

| Component | Version |
|---|---|
| SK-Apart-FPSI | commit `433ff698361534a13315aaad4dd8ebaedf67fc93` |
| volePSI (fork kafei-cy/volepsi, as ZC26's README requires) | commit `f248aa43d4f86b10cdd188aabe4adee32e97f7cf` |
| OpenSSL | tag `openssl-3.5.9`, with ZC26's one-line patch |
| Machine | AMD Ryzen Threadripper 7970X, Ubuntu 22.04, g++ 11.4, CMake 4.5.1 |

## Build

This follows ZC26's README, with two changes: current OpenSSL deprecates `no-ssl2`, and CMake 4 needs `CMAKE_POLICY_VERSION_MINIMUM` for some of volePSI's dependencies. Put the three repositories next to each other in one folder.

```sh
sudo apt-get install build-essential cmake git libomp-dev libssl-dev libtool python3
git clone https://github.com/RWC-Lab/SK-Apart-FPSI.git && git -C SK-Apart-FPSI checkout 433ff698361534a13315aaad4dd8ebaedf67fc93
git clone https://github.com/kafei-cy/volepsi.git && git -C volepsi checkout f248aa43d4f86b10cdd188aabe4adee32e97f7cf
git clone https://github.com/openssl/openssl.git && git -C openssl checkout openssl-3.5.9

# OpenSSL, installed to /usr/local/openssl (does not touch the system OpenSSL)
cd openssl
sed -i 's/^static void x25519_scalar_mulx/void x25519_scalar_mulx/' crypto/ec/curve25519.c
./Configure no-shared enable-ec_nistp_64_gcc_128 no-ssl3 no-comp --prefix=/usr/local/openssl
make depend && make -j32 && sudo make install
cd ..

# volePSI
export CMAKE_POLICY_VERSION_MINIMUM=3.5
cd volepsi
python3 build.py -DVOLE_PSI_ENABLE_BOOST=ON -DVOLE_PSI_ENABLE_GMW=ON -DVOLE_PSI_ENABLE_CPSI=OFF -DVOLE_PSI_ENABLE_OPPRF=OFF
python3 build.py --install=../libvolepsi
cp out/build/linux/volePSI/config.h ../libvolepsi/include/volePSI/
cd ..

# ZC26
cd SK-Apart-FPSI
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOPENSSL_ROOT_DIR=/usr/local/openssl \
  -DvolePSI_DIR=$(cd ../libvolepsi/lib/cmake/volePSI && pwd)
cmake --build build --parallel
```

## Run

From ZC26's build directory, on an otherwise idle machine:

```sh
cd SK-Apart-FPSI/build
sh /path/to/ariadne/baselines/zc26/run_zc26.sh
python3 /path/to/ariadne/baselines/zc26/summarize_zc26.py .
```

The script runs N = M = 2^12, d = 2 and δ = 16, 32, 64, 128 and 256, ten sessions each. Each party is a separate process with `OMP_NUM_THREADS=1`, pinned to its own core, over localhost without network emulation. Party 1 prints the communication ("Comm cost") and the time ("end").

## Our results

`results/` holds the 100 output files of our run; `python3 summarize_zc26.py` gives:

| δ | MB (median) | s (median) | ZC26's Table 2: MB | s |
|---|---|---|---|---|
| 16 | 17.31 | 1.570 | 17.29 | 1.609 |
| 32 | 20.34 | 1.770 | 20.35 | 1.805 |
| 64 | 23.34 | 1.959 | 23.30 | 2.016 |
| 128 | 26.28 | 2.164 | 26.27 | 2.206 |
| 256 | 29.37 | 2.384 | 29.37 | 2.418 |

The communication matches ZC26's paper within 0.2%, and the times are 1.4–2.8% below it.
