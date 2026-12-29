# Baselines: two simpler designs on volePSI's OPRF

Section 10.4 of the paper compares Ariadne with two simpler designs. Both use the OPRF of
Raghuraman and Rindal (RR22) as implemented in volePSI, the library under ZC26's code, so this
folder builds against the same volePSI as `baselines/zc26/`.

- **`expand`: sender-side ball expansion.** The receiver queries the maliciously secure RR22 OPRF
  (`mMalicious = true`) on its N points, which bounds its queries by about N. The sender evaluates
  the OPRF on every grid point of each of its balls, clipped to the domain, and sends Ariadne's table:
  one entry per occurrence of a grid point, a 16-byte tag and the encrypted sender point, padded to
  M (2δ + 1)^d entries and sorted by tag. The receiver looks up each of its points with occurrence
  indices 1, 2, … until a tag is missing and keeps the decrypted points within distance δ. It
  accepts all inputs and resists either malicious party; a cheating sender can only choose its
  table, that is, up to M (2δ + 1)^d points.
- **`covers`: a semi-honest protocol with Ariadne's covers.** The receiver queries the semi-honest
  RR22 OPRF on the distinct cells of its points, padded with dummies to N m^d queries so that their
  number reveals nothing; the sender sends one entry per cell of each of its canonical covers, padded
  to M f^d entries. Semi-honest security needs only short tags; the default is 10 bytes (λ = 40 plus
  the logarithm of the number of tag comparisons). This is the design of van Baarsen et al. for
  arbitrary inputs, with Ariadne's covers and level sets (`src/params.h`).

Both parties run in one process on one thread. A buffering socket carries the OPRF's messages, which
gives their bytes and the number of flights; the table is one more flight. The network model is that
of `bench_protocol`. Every output is checked against the exact answer.

## Build and run

With volePSI installed as in `baselines/zc26/README.md` (the folder `libvolepsi`):

```sh
sh baselines/oprf/run_baselines.sh /path/to/libvolepsi        # writes results/baselines.txt
```

or by hand:

```sh
cmake -S baselines/oprf -B build-oprf -DCMAKE_BUILD_TYPE=Release -DvolePSI_DIR=/path/to/libvolepsi/lib/cmake/volePSI
cmake --build build-oprf --parallel
./build-oprf/bench_baselines expand 2 32 8 2^12 2^12 3
./build-oprf/bench_baselines covers 2 32 32 2^12 2^12 3
```

`bench_baselines expand|covers d u delta N M [reps] [lam=0,1,..] [tag=bytes] [dist=uniform|clustered]`
prints one line per session and a `RESULT` line that `tools/summarize.py` reads.
