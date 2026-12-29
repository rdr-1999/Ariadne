# Baseline: ZC26 on our machine

Section 10 of the paper compares Ariadne with the OPPRF-based protocol of Zhang et al. ("Breaking the Curse of Dimensionality: Fuzzy PSI without O((log δ)^d) Overhead", ACM CCS 2026; ZC26 below), on ZC26's benchmark grid in Section 10.5 (Table 7) and behind an emulated network in Section 10.7 (Table 8). We ran ZC26's public code on the machine behind our numbers, on every cell of its benchmark grid and behind the same emulated LAN and WAN as Ariadne, so every comparison in the paper is between two codes on one machine. This folder holds what reproduces those runs and their raw outputs. We do not redistribute ZC26's code; it is at https://github.com/RWC-Lab/SK-Apart-FPSI.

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

## The whole grid

`run_zc26_grid.sh` runs ZC26's code on every cell of its Table 2 (N = M = 2^8, 2^12 and 2^16; d = 2, 3
and 4; δ = 16 to 256), 10, 5 and 3 sessions per cell by default, in about 1.5 hours. Each party is a
separate process with `OMP_NUM_THREADS=1`, pinned to its own core, over localhost without network
emulation; party 1 prints the communication ("Comm cost") and the time ("end"). From ZC26's build
directory, on an otherwise idle machine:

```sh
cd SK-Apart-FPSI/build
sh /path/to/ariadne/baselines/zc26/run_zc26_grid.sh
python3 /path/to/ariadne/baselines/zc26/summarize_zc26.py .
```

`python3 tools/summarize.py paper-results baselines/zc26/results`, from the root of the artifact, puts
these medians next to Ariadne's numbers.

## Emulated network

To compare measured LAN and WAN times with Ariadne's two-process runs (`tools/run_net.sh`), run ZC26's code
behind the same tc netem emulation of the loopback device (`tools/netem.sh`: 10 Gbit/s with 0.02 ms RTT,
then 400 Mbit/s with 80 ms RTT), at N = M = 2^8 and 2^12, d = 2, δ = 32:

```sh
cd SK-Apart-FPSI/build
sudo sh /path/to/ariadne/baselines/zc26/run_zc26_net.sh 10
python3 /path/to/ariadne/baselines/zc26/summarize_zc26.py . net
```

The script removes the emulation when it ends, also if it is interrupted.

## Our results

`results/` holds the outputs of party 1 of our runs (those of party 0 are empty): 270 sessions on the grid
and 40 behind the emulated network. `python3 summarize_zc26.py` gives the medians next to the values of
ZC26's Table 2:

| N = M | d | delta | runs | MB (median) | s (median) | reported MB | reported s |
|---|---|---|---|---|---|---|---|
| 2^8 | 2 | 16 | 10 | 1.91 | 0.423 | 1.91 | 0.385 |
| 2^8 | 2 | 32 | 10 | 2.06 | 0.435 | 2.06 | 0.387 |
| 2^8 | 2 | 64 | 10 | 2.24 | 0.450 | 2.24 | 0.401 |
| 2^8 | 2 | 128 | 10 | 2.41 | 0.466 | 2.39 | 0.421 |
| 2^8 | 2 | 256 | 10 | 2.57 | 0.478 | 2.57 | 0.439 |
| 2^8 | 3 | 16 | 10 | 3.41 | 0.494 | 3.41 | 0.426 |
| 2^8 | 3 | 32 | 10 | 3.84 | 0.520 | 3.86 | 0.452 |
| 2^8 | 3 | 64 | 10 | 4.50 | 0.571 | 4.50 | 0.565 |
| 2^8 | 3 | 128 | 10 | 4.96 | 0.601 | 4.92 | 0.616 |
| 2^8 | 3 | 256 | 10 | 5.40 | 0.627 | 5.39 | 0.642 |
| 2^8 | 4 | 16 | 10 | 7.10 | 0.669 | 7.09 | 0.659 |
| 2^8 | 4 | 32 | 10 | 8.25 | 0.725 | 8.20 | 0.695 |
| 2^8 | 4 | 64 | 10 | 9.38 | 0.782 | 9.36 | 0.755 |
| 2^8 | 4 | 128 | 10 | 10.83 | 0.895 | 10.92 | 0.894 |
| 2^8 | 4 | 256 | 10 | 11.98 | 0.960 | 11.91 | 0.937 |
| 2^12 | 2 | 16 | 5 | 17.33 | 1.564 | 17.29 | 1.609 |
| 2^12 | 2 | 32 | 5 | 20.34 | 1.759 | 20.35 | 1.805 |
| 2^12 | 2 | 64 | 5 | 23.32 | 1.946 | 23.30 | 2.016 |
| 2^12 | 2 | 128 | 5 | 26.30 | 2.158 | 26.27 | 2.206 |
| 2^12 | 2 | 256 | 5 | 29.36 | 2.385 | 29.37 | 2.418 |
| 2^12 | 3 | 16 | 5 | 41.72 | 3.085 | 41.73 | 3.036 |
| 2^12 | 3 | 32 | 5 | 49.41 | 3.613 | 49.19 | 3.577 |
| 2^12 | 3 | 64 | 5 | 56.85 | 4.181 | 56.85 | 4.144 |
| 2^12 | 3 | 128 | 5 | 64.72 | 4.740 | 64.69 | 4.651 |
| 2^12 | 3 | 256 | 5 | 72.41 | 5.307 | 72.51 | 5.302 |
| 2^12 | 4 | 16 | 5 | 98.63 | 7.138 | 98.62 | 6.901 |
| 2^12 | 4 | 32 | 5 | 117.29 | 8.491 | 117.30 | 8.091 |
| 2^12 | 4 | 64 | 5 | 135.67 | 9.936 | 135.40 | 9.477 |
| 2^12 | 4 | 128 | 5 | 154.70 | 11.510 | 155.10 | 10.870 |
| 2^12 | 4 | 256 | 5 | 173.27 | 12.980 | 173.70 | 12.360 |
| 2^16 | 2 | 16 | 3 | 264.66 | 22.278 | 264.90 | 23.580 |
| 2^16 | 2 | 32 | 3 | 312.58 | 26.422 | 312.60 | 27.500 |
| 2^16 | 2 | 64 | 3 | 360.64 | 31.088 | 360.60 | 32.960 |
| 2^16 | 2 | 128 | 3 | 408.87 | 35.449 | 409.00 | 36.690 |
| 2^16 | 2 | 256 | 3 | 456.97 | 39.666 | 456.80 | 40.110 |
| 2^16 | 3 | 16 | 3 | 658.41 | 57.502 | 657.60 | 55.640 |
| 2^16 | 3 | 32 | 3 | 778.36 | 73.919 | 778.40 | 68.780 |
| 2^16 | 3 | 64 | 3 | 899.30 | 81.302 | 899.60 | 78.200 |
| 2^16 | 3 | 128 | 3 | 1024.13 | 92.812 | 1025.00 | 90.560 |
| 2^16 | 3 | 256 | 3 | 1149.18 | 105.338 | 1149.00 | 102.300 |
| 2^16 | 4 | 16 | 3 | 1568.49 | 149.438 | 1568.00 | 140.300 |
| 2^16 | 4 | 32 | 3 | 1866.27 | 182.463 | 1866.00 | 170.000 |
| 2^16 | 4 | 64 | 3 | 2164.73 | 212.895 | 2166.00 | 200.900 |
| 2^16 | 4 | 128 | 3 | 2466.03 | 248.257 | 2467.00 | 233.900 |
| 2^16 | 4 | 256 | 3 | 2766.52 | 282.525 | 2767.00 | 268.900 |

The communication matches ZC26's paper within 1% in every cell. The times are within −6% and +16% of
it: from 3% faster to 16% slower for 2^8 points, 1–6% faster for 2^12 and 2^16 points in the plane,
and 0–8% slower in the other cells.

Behind the emulated network (`python3 summarize_zc26.py results net`), at d = 2 and δ = 32:

| Network | N = M | MB (median) | s (median) | ZC26's Tables 2 and 4: MB | s |
|---|---|---|---|---|---|
| LAN | 2^8 | 2.06 | 0.437 | 2.06 | 0.387 |
| LAN | 2^12 | 20.33 | 1.781 | 20.35 | 1.805 |
| WAN | 2^8 | 2.06 | 2.310 | 2.06 | 2.135 |
| WAN | 2^12 | 20.34 | 4.155 | 20.35 | 4.321 |
