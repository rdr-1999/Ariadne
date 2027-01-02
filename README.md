# Ariadne: maliciously secure fuzzy PSI for L∞ (C++ implementation)

Ariadne is the fuzzy PSI protocol of the paper *Ariadne: Fuzzy PSI Secure Against Both Parties* by Riddhiman Dutta Roy and Arpita Patra ([Cryptology ePrint Archive, Paper 2026/3623](https://eprint.iacr.org/2026/3623)). A copy of the paper is in [`paper/ariadne-eprint-2026-3623.pdf`](paper/ariadne-eprint-2026-3623.pdf). To cite the paper, see [Citation](#citation).

This is a from-scratch C++17 implementation of Ariadne, covering everything the protocol needs:

- the prime-order curve y² = x³ + 20 over a 255-bit field, whose order p has p − 1 = 6p′, with GLV scalar multiplication and 8-lane AVX-512 IFMA arithmetic;
- covers with a level set Λ, segments of width β, the instance tree and its classes [§5, §6];
- key groups: the bit positions of a coordinate share one VOLE key per group of w bits, with Δ_t = 2^{e_t}·Δ_group [§6];
- the committed path-bound OPRF: θ-maps from F_p′ to Z_p and Naor–Reingold values in the exponent [§6];
- all five messages of the protocol [§7]:
  - ElGamal commitments to the sacrificed instances;
  - the bit check;
  - the Fischlin proof;
  - the link and DLEQ Σ-proof;
  - the U-values;
  - the edge check;
  - the table with occurrence indices;
- F_bVOLE secure against malicious parties, from dual LPN (see "The VOLE" below), or as the ideal functionality of the proofs;
- the semi-honest variant (no proofs, no edge check), for the cost of its checks;
- a radius per sender point: each sender point can have its own radius from a public set R of allowed radii, with δ = max R (see "A radius per sender point"); R = {δ}, the default, is the protocol with one radius;
- a two-process benchmark over TCP (`bench_net`), for emulated networks (`tools/netem.sh`, `tools/run_net.sh`);
- two simpler designs on volePSI's RR22 OPRF, in `baselines/oprf/`: sender-side ball expansion with a maliciously secure OPRF, and a semi-honest protocol with Ariadne's covers.

The only dependency is OpenSSL's `libcrypto`, for randomness (`RAND_bytes`). The tests also use it to cross-check our SHAKE256.

## Build and run

You need an x86-64 CPU with AVX-512 IFMA (Ice Lake or newer, or Zen 4), g++ 11 or newer and OpenSSL 3. Without IFMA (or without AVX-512), everything still builds and runs on the scalar paths, several times slower.

```
make            # builds tests, tools and benchmarks into build/
make test       # all correctness tests, then the cross-checks with the reference model
sh run_benchmarks.sh 32          # full run behind the paper's numbers (32 threads where threads are used)
sh run_benchmarks.sh 32 --quick  # smoke test in about 2 minutes, into results-quick/; not the paper's numbers
python3 tools/summarize.py results   # the tables below, from results/*.txt (run_benchmarks.sh writes them to results/summary.md)
python3 tools/summarize.py paper-results baselines/zc26/results   # the paper's tables, with ZC26's code on the same machine
sudo sh tools/run_net.sh           # two processes over TCP behind tc netem (LAN, then WAN) into results/net.txt
sh tools/edge_alternate.sh         # only the timing experiment, the full run's last step (12 minutes; run it alone)
sh tools/radii.sh                  # only the benchmarks of a radius per sender point, a step of the full run (5 minutes; run it alone) into results/radii.txt
python3 tools/edge_alternate.py paper-results/edge_alternate.txt   # the experiment's statistics, for the paper's run
sh baselines/oprf/run_baselines.sh /path/to/libvolepsi   # the two simpler designs (needs volePSI) into results/baselines.txt
```

The full run takes about two and a half hours on our machine (154 minutes for the paper's run), of which about 5 minutes go to the benchmarks of a radius per sender point (`tools/radii.sh`) and 12 to the timing experiment at the end. Most of it goes to the cells of the ZC26 grid that take the longest: d = 4 at N = 2^12 and d = 3 at N = 2^16, one thread each. To keep the run going if the connection drops, start it with `nohup sh run_benchmarks.sh 32 > run.log 2>&1 &`. The slowest cells run just before the timing experiment, so an interrupted run keeps everything before them. Runs whose memory need exceeds the machine's free memory are skipped, with a line in the output saying so:

- the run in the GRS23 setting needs about 12 GB;
- the balanced run with 2^20 points per side needs about 30 GB (it is skipped below 48 GB of free memory);
- the others need at most about 15 GB.

`make test` runs the unit tests and the protocol tests:

- every honest session against brute force, over 8 parameter sets, including d = 3, u = 64 and the semi-honest variant, and over 7 more with a radius per sender point, whose receiver points include, for some sender points, one at exactly the point's radius and one just past it;
- every attack in the tests aborts with the reason the reference model gives; with a radius per sender point, table entries whose radius is outside R, or whose point lies outside its own radius, are ignored, without an abort.

When python3 with `gmpy2` is installed, `make test` then also runs two cross-checks with the reference model `tools/ref/mfpsi_ref.py` (spec v1.1):

- **Parameters.** The parameters and the public structure (covers, segments, nodes, classes, DLEQ batches, the parameter encoding) agree with the reference model on 19 parameter sets, 6 of them with a radius per sender point.
- **Interop.** Our sender runs against the Python receiver, and the Python sender against our receiver, message by message, on 22 sessions: full and semi-honest; d = 1, 2 and 3; key groups w = 1, 4 and 16; three sets of allowed radii.

The constants in `src/consts.h` and `src/consts52.h` are generated by `tools/gen_consts.py` (`make consts`). The script also verifies them:

- q, p and p′ are prime, and p − 1 = 6p′;
- #E = p, so the curve has no cofactor, and it has no small embedding degree;
- θ has order p′ in Z_p;
- the GLV basis and Babai's rounding split every scalar into halves of at most 127 bits (checked on 20,000 random scalars);
- the generators g and h equal the spec's hash-derived points.

**How the curve was chosen.** The search is deterministic, and `python3 tools/find_curve.py` repeats it (about a second with `gmpy2`, ten without) and checks that it yields the constants above. It draws 255-bit candidates q from Python's Mersenne Twister seeded with 7, sets the top bit and moves q to the class 7 mod 12 (q ≡ 1 mod 3 gives j-invariant 0 and the GLV endomorphism, q ≡ 3 mod 4 square roots by one exponentiation). It stops at the first prime q, the 1,536th, for which a curve y² = x³ + b has prime order p ≡ 7 mod 12 with (p − 1)/6 prime, and b = 20 is the smallest coefficient that gives this order. The remaining properties (no small embedding degree, p + 1 = 4 · 17 · p″ with p″ prime) were checked afterwards, not searched for.

## Code map (paper section in brackets)

| File | Contents |
|---|---|
| `src/field.h` | 4×64 Montgomery arithmetic for F_q, Z_p and F_p′; inversion, square roots, batch inversion |
| `src/simd.h` | `F8`: 8 field elements per AVX-512 vector (5×52-bit limbs, IFMA); Jacobian formulas; complete projective formulas (Renes–Costello–Batina, a = 0) |
| `src/hash.h` | Keccak and SHAKE256, scalar and 8-way (AVX-512); the spec's domain-separated hash H; AES-CTR PRG |
| `src/curve.h` | Jacobian arithmetic; SEC1 compression with full validation; GLV with width-5 wNAF; signed 8-bit fixed-base comb; Straus and Pippenger multi-exponentiation; hashing to the curve (for the base OTs) |
| `src/batch.h` | 8-lane batches: fixed-base and variable-base multiplication, decoding with validation, and the paired multi-exponentiations of the edge check |
| `src/params.h` | Covers, level sets, segments, the instance tree, classes and DLEQ batches [§5, §6]; the allowed radii R and the bound f over R; a line-by-line port of the reference model's `Params` |
| `src/util.h` | Threads, parallel sort, timers, the spec's encodings, θ-maps (a 32×256 fixed-base table in Z_p) |
| `src/protocol.h` | Sender and receiver: M1 to M5, the Σ-proofs, the Fischlin proof, the edge check, the table and the output [§7]; the tampering hooks of the attack tests |
| `src/vole.h` | F_bVOLE from dual LPN, secure against malicious parties: GGM-based single-point VOLE with Wolverine's consistency check (the receiver's) and a MAC check on the COPEe correlations (the sender's), an expand-accumulate code, COPEe base correlations, Masny–Rindal base OTs and KOS OT extension; derandomization to the receiver's bits; key groups |
| `src/session.h` | One session with both parties in one process; random sets, and a radius per sender point (`add_radii`) |
| `src/net.h` | Length-prefixed messages over TCP, for `bench_net` |
| `bench/common.h` | Helpers of the benchmarks: set sizes, the exact answer, clustered inputs |

| Program | Output in `results/` | Measures |
|---|---|---|
| `bench_core`, `bench_simd` | `core.txt`, `simd.txt` | unit costs of the scalar and 8-lane arithmetic |
| `bench_protocol` | `headline.txt` | d = 2, u = 32, δ = 32, N = M = 2^12: the default (w = 16, LPN noise weight 128), the ideal F_bVOLE, w = 1, noise weight 64, clustered points, the semi-honest variant, multi-threaded |
| | `headline_u64.txt` | the same setting with 64-bit coordinates, as in ZC26's implementation |
| | `keys.txt` | the key-group knob w = 1, 4, 8, 16, 32 at the headline setting, and w = 1 and 16 at 2^8 and 2^16 |
| | `levels.txt` | the level-set knob Λ at the headline setting, and two level sets at d = 3 |
| | `zc_2e8.txt`, `zc_2e12.txt`, `zc_2e16.txt` | the grid of ZC26's Table 2 (N = M = 2^8, 2^12, 2^16; d = 2, 3, 4; δ = 16 to 256), one thread |
| | `edge.txt` | the headline setting with the earlier, class-ordered edge check (`edge=fast`), on uniform and clustered points |
| | `table.txt` | the headline setting with every sender coordinate where its cover has the fewest or the most cells (`dist=aligned`, `dist=misaligned`), with the default table build and with the earlier one (`table=fast`) |
| | `smalldelta.txt` | d = 2, N = M = 2^12 with δ = 4 to 8, and with the single level Λ = {0} (ball expansion with Ariadne's OPRF) for δ = 4, 8, 16 |
| | `threads.txt` | N = M = 2^16, 2^18 and 2^20, multi-threaded |
| | `unbalanced.txt`, `grs23.txt` | unbalanced sets, and the setting of GRS23 |
| `tools/edge_alternate.sh` | `edge_alternate.txt` | the timing experiment, the last step of `run_benchmarks.sh`: the headline setting with both schedules of the edge check on uniform and clustered points, in ten rounds of four `bench_protocol` processes on one pinned core (on its own, run it alone); `tools/edge_alternate.py` prints its statistics |
| `tools/radii.sh` | `radii.txt` | a radius per sender point at the headline setting: one radius; all radii 1–32; every point at 32 with all radii allowed; the menu {8, 16, 32}; every point at the smallest radius, and at the radius with the largest cover; clustered points; the semi-honest variant. Then all radii at δ = 16, 64, 128 and 256 (a step of `run_benchmarks.sh`; on its own, run it alone) |
| `bench_net` | `net.txt` | two processes over TCP behind tc netem, LAN and WAN, N = M = 2^8 and 2^12 (`sudo sh tools/run_net.sh`): measured time against the model |
| `baselines/oprf/` | `baselines.txt` | sender-side ball expansion with volePSI's maliciously secure RR22 OPRF, and a semi-honest protocol with Ariadne's covers and its semi-honest OPRF (`run_baselines.sh`; needs volePSI) |
| `tests/party.cpp` | | one party over stdin/stdout, for `tools/interop.py` |
| `paper-results/` | | the raw output of the runs behind the paper's numbers, in the same files as `results/` (with `net.txt` and `baselines.txt`); `machine.txt` records the machine, `run.log` the output of the run (the tests that preceded the benchmarks, with 19 parameter sets and 22 interop sessions, and the progress and statistics of the timing experiment), `net_run.log` that of `tools/run_net.sh`, and `summary.md` the tables of `python3 tools/summarize.py paper-results baselines/zc26/results` |
| `baselines/zc26/` | `results/` | ZC26's public code run on our machine, on its whole grid (`run_zc26_grid.sh`) and behind tc netem (`run_zc26_net.sh`): versions, build steps, run scripts and our raw outputs |
| `tools/lpn_bound.py` | | the bound on linear tests against the VOLE's code (paper Appendix A, "Choosing the LPN Parameters") and its two checks |
| `tools/bounds.py` | | the concrete security bounds of the paper's Section 9 (Theorems 9.1 and 9.2) and of its VOLE theorem (Theorem 8.1) at the headline setting, against the running time T (standard library only) |
| `tools/find_curve.py` | | repeats the deterministic search that produced the curve (paper Appendix B, "Curve Parameters") |

`bench_protocol d u delta N M [threads] [reps] [lam=0,1,..] [vole=lpn|dealer] [w=16] [lpn_t=128] [lpn_kb=40] [mode=full|semi] [dist=uniform|clustered|aligned|misaligned] [edge=fixed|fast] [table=fixed|fast] [seed=1000] [radii=fixed|all|LIST] [rchoice=uniform|min|max|worst]` runs `reps` sessions on fresh random sets; session r draws its inputs from seed + r, so runs with different seeds use different inputs. It checks every output against the exact answer, which it computes by hashing the sender's points into cells of side δ + 1. With `radii=` (`all` for 1, …, δ, or a list of radii and ranges whose largest is δ, such as `8,16,32` or `1-4,8,16-32`), every sender point gets a radius from that set: drawn uniformly, or by `rchoice=` the same for every point, the smallest (`min`), δ (`max`) or the radius with the largest cover (`worst`). The exact answer then counts each sender point within its own radius, and the `RESULT` line also gives `radii`, `rchoice` and `f`. It prints the following, then a `RESULT` line that `tools/summarize.py` parses:

- per-step times and sizes;
- the receiver's M4 phases (proof checks, Y values, edge check);
- the communication;
- medians over the repetitions;
- the network model;
- the peak memory.

N is always the receiver's set and M the sender's.

## What is measured

- **Computation.** Both parties run in one process, one after the other. Each step is timed (wall-clock and CPU). "Compute" is the sum of all steps of both parties, including the VOLE, since each party waits for the other's message.
- **Network.** `bench_protocol` models the network: LAN and WAN times add (bytes × 8 / bandwidth) and RTT/2 per message flight to the computation. The settings are those of ZC26: LAN at 10 Gbps with 0.02 ms RTT, and WAN at 400 Mbps with 80 ms RTT. `bench_net` checks the model: the two parties run as separate processes (forked, or on two hosts with `role=S` and `role=R`) and exchange the same flights over TCP, and the receiver measures the time from the start signal to its output on the same monotonic clock as the sender. `sudo sh tools/netem.sh lan|wan|off` emulates the two networks on the loopback device with tc netem (and raises the TCP buffer limits for the WAN's 4 MB bandwidth-delay product); `sudo sh tools/run_net.sh` runs N = M = 2^8 and 2^12 under both and prints the measured time next to the model's. `baselines/zc26/run_zc26_net.sh` runs ZC26's code under the same emulation.
  - Ariadne has 11 flights: the VOLE's six messages V1–V6, then M1–M5 (see "The VOLE" for why they do not overlap).
  - The semi-honest variant has 5 (V1 | V2 | V3 with M1 | V4 and V6 with M2 | V5 with M3). With the ideal F_bVOLE, the malicious protocol has 5 and the semi-honest variant 3.
- **Communication.** MB means 2^20 bytes, and every byte of every message is counted. The protocol's own messages agree with the reference model's sizes and with the paper's Table 3 (13.633 MB at the headline setting).
- **Threads.** The comparison with ZC26 uses one thread, as their numbers do. With T threads, the steps that dominate run in parallel:
  - exponentiations (8 per vector), decoding, the table, the sorts and hashing;
  - the VOLE: GGM trees, the code expansion, the consistency sums, COPEe and the base OTs.
- **Points.** `uniform` draws the receiver's points so that half of them lie within δ of a sender point. It adds one near miss at distance δ + 1 and the corners of the domain. `clustered` puts every point into 16 clusters of side 2δ, so cells, cover balls and matches pile up. With a radius per sender point, the points are drawn the same way, so fewer of them match: a point planted near a sender point matches only within that point's own radius.

## Results

The paper's numbers come from one full run of `sh run_benchmarks.sh 32` followed by `sudo sh tools/run_net.sh`, on an AMD Ryzen Threadripper 7970X (Zen 4, 32 cores, 256 GB, Ubuntu 22.04, g++ 11.4, bare metal), from `sh baselines/oprf/run_baselines.sh` (`baselines.txt`, which does not use Ariadne's code, from an earlier run on the same machine), and from ZC26's public code on the same machine (`baselines/zc26/`). The raw output is in `paper-results/`, and `python3 tools/summarize.py paper-results baselines/zc26/results` turns it into the tables of `paper-results/summary.md`, with every Ariadne cell of the ZC26 grid next to the median of ZC26's code. The run took 154 minutes, including the benchmarks of a radius per sender point (`radii.txt`) and the timing experiment. Its 99 settings, the 6 of `tools/run_net.sh` and the 15 of the baselines matched the exact answer in every session, and so did the 120 sessions of the timing experiment. The first setting of `radii.txt`, one radius at the headline setting, sends the same 26.09 MB as the headline run and takes 6.20 s on the LAN, 0.4% less. A new run writes to `results/` and leaves `paper-results/` alone.

| d = 2, u = 32, δ = 32, N = M = 2^12, one thread | Protocol MB | VOLE MB | Total MB | LAN s | WAN s |
|---|---|---|---|---|---|
| Ariadne, w = 16, LPN noise weight 128 (default) | 13.63 | 12.46 | 26.09 | 6.231 | 7.196 |
| Ariadne, 32 threads | 13.63 | 12.46 | 26.09 | 0.582 | 1.548 |
| Ariadne, w = 1 (DDH only) | 13.63 | 76.36 | 89.99 | 9.518 | 11.77 |
| Ariadne, ideal F_bVOLE | 13.63 | – | 13.63 | 5.403 | 5.878 |
| Ariadne, u = 64 (the coordinate width of ZC26's code) | 16.92 | 24.91 | 41.83 | 8.888 | 10.17 |
| Semi-honest variant | 12.30 | 12.37 | 24.67 | 4.295 | 4.992 |
| Ariadne, a uniform radius from R = {1, …, 32} per sender point (`radii.txt`) | 18.95 | 12.46 | 31.41 | 6.599 | 7.671 |
| Sender-side ball expansion, malicious RR22 OPRF (`baselines/oprf/`) | | | 396.76 | 5.170 | 13.80 |
| Semi-honest protocol with Ariadne's covers, RR22 OPRF (`baselines/oprf/`) | | | 7.12 | 0.138 | 0.802 |
| ZC26 (semi-honest), its code on our machine, LAN and WAN emulated | | | 20.34 | 1.781 | 4.155 |

Ariadne's LAN and WAN times, and those of the two baselines, add the network model to the measured computation; ZC26's are measured behind tc netem. Ariadne's table tags have 256 bits (see "Security level" below); the 16 extra bytes per table entry, over 128-bit tags, add 3.06 MB at the headline setting. At the headline setting, the VOLE takes 0.81 s, the receiver's M4 takes 3.60 s (proof checks 0.27 s, U-values and Y values 1.94 s, edge check 1.38 s) and the sender's M5 0.62 s. Λ = {0, 1, 3, 5} instead of the default {0, …, 5} saves 19% of the time for 9.3% more communication (`levels.txt`). At d = 3, the smaller level sets save little time, since the sender computes every entry of the padded table, f_max^d per point.

**Emulated network** (`net.txt`). With two processes over TCP behind tc netem, the measured times exceed the model's by at most 0.3% on the LAN and by 3.5–7.5% on the WAN, mostly through TCP's slow start: at 2^12, 6.245 s on the LAN and 7.735 s on the WAN. Behind the same emulation, ZC26's code takes 1.781 s and 4.155 s; at 2^8, Ariadne is faster than ZC26 on the WAN, 1.576 s against 2.310 s.

**Against ZC26 on its grid** (one thread, both codes on our machine): in the plane, Ariadne needs 1.08–1.35× ZC26's communication and 3.1–4.2× its time for N = M = 2^12 and 2^16 (28–35% more communication at 2^12 and 8–22% more at 2^16; with 128-bit tags it would send from 7% less to as much at 2^16). At 2^8 the VOLE's fixed part (about 1 MB per key) makes it 2.7–3.1× the communication and 2.2–2.6× the time. The ratios grow with d, since the table holds f^d entries per sender point and the instance tree has about 41, 224 and 1,307 nodes per receiver point at d = 2, 3, 4 (δ = 32). In the setting of GRS23, Ariadne sends 3,103 MB, 26× less than their 85.6 GB estimate with GB = 10^9 bytes (28× with GB = 2^30), in 44.7 s with 32 threads.

**Two simpler designs** (`baselines.txt`, d = 2, N = M = 2^12 unless noted). Sender-side ball expansion, whose table entries have 16-byte tags, sends 8.26, 27.8, 103 and 397 MB at δ = 4, 8, 16 and 32, against Ariadne's 17.6, 19.9, 22.7 and 26.1 MB (`smalldelta.txt`), and takes 0.11, 0.34, 1.30 and 5.17 s on the LAN, against 3.58, 4.19, 4.88 and 6.23 s; on the WAN, it takes 13.8 s at δ = 32 against Ariadne's 7.20 s. At d = 3 and δ = 16 it sends 3,931 MB in 48.9 s, against Ariadne's 74.1 MB in 16.2 s. The semi-honest protocol with Ariadne's covers sends 2.50 to 7.12 MB for δ = 4 to 32 in 0.06 to 0.14 s, 105 MB in 3.32 s at 2^16, and 30.1 MB in 0.54 s at d = 3 and δ = 16, less data and less time than ZC26 in every setting we ran.

With 32 threads, N = M = 2^16 takes 6.85 s, 2^18 takes 27.3 s and 2^20 takes 106 s, with 6.7 and 26.8 GB of peak memory for both parties at 2^18 and 2^20 (`threads.txt`). At 2^16 with w = 16, each key's code is 128 MB, so the code's random reads leave the cache, and the VOLE takes 21 of the 94 seconds on one thread. With w = 1, each of the 64 codes is 8 MB and stays in the cache, so a session takes 9% less time, for 19% more communication (`keys.txt`).

## A radius per sender point

The parameters can include a public set R of allowed radii, with δ = max R. A sender point is then a pair (q, r) with r ∈ R; in the code, a `Pt` with r after its d coordinates. The receiver outputs (q, r) for every sender point that lies within distance r of one of its points. R = {δ}, the default, is the protocol with one radius: its messages are the same byte for byte, and so are the test vectors, the parameter checks and the interop sessions of that protocol.

With more than one radius, five things change:

- **Covers.** The sender covers each point's own ball, clipped to the domain, at the levels of the same Λ, which depends on δ alone. A cover is still a partition, so a pair within its radius meets in exactly one cell, and the receiver evaluates the same m^d cells per point.
- **Table entries.** Each entry carries the radius after the point: 1 byte for δ < 256, 2 for δ < 2^16.
- **Padding.** Every point fills f^d slots, where f is the largest cover over all r ∈ R, all positions and the balls clipped at the domain's edges. So neither the table's size nor the sender's work depends on the radii, as for the positions with one radius. At δ = 32 with Λ = {0, …, 5}, f = 9 for all radii 1–32 (the worst radius is 30), against 7 for one radius: 81 slots per point in the plane instead of 49. The reason is that a ball's side of length 61 can straddle a multiple of 32 so that neither half holds a whole block of 32, and it splits into 16 + 8 + 4 + 2 + 1 and 16 + 8 + 4 + 2; a side of 65 always holds one. A menu whose radii all have covers of at most 7 cells per side, such as {8, 16, 32}, keeps f = 7.
- **The receiver's filter.** The receiver keeps a decrypted (q, r) only if r ∈ R and its point lies within distance r of q. Any other entry is ignored, never an abort, so the receiver's behaviour after M5 does not depend on which entries it could decrypt.
- **The parameter encoding.** It includes R when R has more than one radius (after the key-group width: `'R'`, the number of radii in 2 bytes, each radius in 8 bytes), so the session id binds R.

The VOLE, the path-bound OPRF, the link proof and the edge check do not change: they involve only the receiver's cells, which depend on Λ, and so on δ alone. The receiver learns the radius of every sender point it matches. It would learn part of it in any case: the cell in which a pair meets depends on the radius, so a simulator for a cheating receiver needs the radius to place the match. A cheating sender can label each box of its table with a point and a radius of R; the receiver counts the box only within that radius.

`tools/radii.sh` measures the cost at the headline setting and for δ = 16 to 256 (`radii.txt`, summarized by `tools/summarize.py`). Its pair of runs with every point at the smallest radius and every point at the radius with the largest cover checks that the sender's table takes the same time whatever the radii.

In the paper's run (`paper-results/radii.txt`), a uniform radius from 1–32 per sender point costs 31.41 MB and 6.60 s on the LAN at the headline setting, against 26.09 MB and 6.20 s with one radius in the same run: 20% more communication and 6% more time (also 6% against the 6.23 s of the main run, the comparison in the paper's Table 11), almost all of it in the sender's M5 (1.01 s instead of 0.62 s, for 12.97 MB instead of 7.66 MB); the receiver's time grows by 0.4%. The menu {8, 16, 32} keeps f = 7 and costs 26.29 MB (0.7% more, the radius byte) in the same time. With all radii up to δ, f is 7, 9, 11, 13 and 15 for δ = 16, 32, 64, 128 and 256 (6, 7, 8, 9 and 10 with one radius), and the communication grows by 10–54% and the time by 4–17% against Ariadne's cells of the ZC26 grid, with one radius (`zc_2e12.txt`). M5 took 1.008–1.029 s over the 20 sessions in which every point had a uniform radius, the radius 32, the radius 1 or the radius 30, and the medians of the four kinds differ by at most 0.2%.

## The VOLE

The proofs assume an ideal F_bVOLE; `vole=dealer` runs exactly that, so it gives the cost of the protocol alone. `vole=lpn` (the default) runs a concrete F_bVOLE secure against malicious parties (`src/vole.h`).

**Key groups.** The bit positions of each coordinate are cut into groups of w consecutive bits. A group g has one key Δ_g, and position t gets Δ_t = 2^{e_t}·Δ_g with e_t = t₀ mod w; both parties just scale their VOLE values by 2^{e_t}. w = 1 gives one independent key per position, and the PRF needs DDH only. A larger w leaves d·⌈u/w⌉ keys, and the PRF then needs (2^w − 1)-power DDH. This curve resists Cheon's attack on such assumptions: p − 1 = 6p′ and p + 1 = 4 · 17 · (a 249-bit prime), so at most about 3 bits are lost for any w ≤ 32. The default is w = 16 (4 keys at d = 2, u = 32).

**Per key group**, the parties make a random VOLE of length n_g = n_inst × (positions in the group) with field inputs, following Wolverine (Weng et al., S&P 2021):

- **Noise.** The receiver picks regular noise: t positions, one per block, with uniform nonzero values (t = 128 by default, `lpn_t`). The code length t·B is at least 4·n_g.
- **Single-point VOLEs.** For each noise position, the sender builds a GGM tree. The receiver learns all its leaves except at its position, through one OT per level (KOS OT extension from 128 Masny–Rindal base OTs), and the sender sends d = K_β − Σ leaves − ψ, which gives the receiver the leaf plus β·Δ_g. The sum runs over the B leaves of the block; a tree has 2^h ≥ B leaves, and ψ = leaf_field(XOR of the unused leaves) (ψ = 0 if 2^h = B). An honest receiver knows every unused leaf; without ψ, a receiver that punctured an unused leaf would learn every used leaf, read K_β off d and then Δ_g.
- **Base correlations.** The MACs on the noise values come from COPEe (Keller–Orsini–Scholl, CCS 2016). The sender's choice bits in 252 base OTs per group are the bits of Δ_g, so the key is the same in every correlation by construction. Two more base correlations per group mask the two checks.
- **The sender's check (COPEe).** With coefficients ρ from a hash of the sender's message, the receiver sends y = Σ ρ_l y_l + y′ and its MAC, where y′ is one mask (V4). The sender aborts unless the MAC equals Σ ρ_l K_l + K′ + y·Δ_g. Only base correlations enter.
- **The receiver's check (the trees).** With χ uniform in F_p′ from a hash of the sender's message and the other mask y*, the receiver sends x′ = Σ χ_α β − y* (V4). The sender returns a 256-bit hash of V_S = Σ χ_i v_i − K* + x′·Δ_g (V5), and the receiver aborts unless it equals the hash of V_R = Σ χ_i w_i − M*.
- **Expansion.** Both sides compress their length-t·B vectors with an expand-accumulate code (Boyle et al., CRYPTO 2022): prefix sums, then 40 terms per output (`lpn_kb`) at uniform positions with uniform 128-bit coefficients. Each output sums its integer products and reduces once. The code's seed is a hash of the session and of a 16-byte nonce that the receiver sends in V2: the LPN bound below holds for all but 2^-40 of the seeds, and a seed that another party could choose could be searched for among those.
- **Derandomization.** After its check, the receiver sends c = x − r for every real and sacrificed input (32 bytes each; V6), and the sender sets K ← K − c·Δ_t; the bit-check mask keeps x = r.

The VOLE takes six messages and runs before the protocol: V1 | V2 | V3 | V4 | V5 | V6 | M1 | M2 | M3 | M4 | M5, 11 flights.

**Why this order.** Before its check, the receiver sends nothing computed from its leaves, its MACs, its LPN outputs or its inputs: x′ is masked by y*, and the COPEe check involves only base correlations. A deviating sender thus fixes its guess, the hash it returns in V5, without any information on the noise, and learns only whether the guess holds: the static leakage on the LPN noise (Boyle et al., CRYPTO 2019) that Wolverine and Ferret rely on. Everything the receiver sends afterwards, the corrections and then M2 with its openings of the sacrificed instances, comes from correlations that passed the check, and the corrections are masked by LPN outputs that stay pseudorandom under that leakage. Opening MACs before the check would not be covered: the openings in M2 are raw MACs, and a sender that changed d in one tree would see, in each of them, an error that depends on that tree's noise position. Sending V5 with M1 and V6 with M2 would save two flights, but M1 needs the corrections of the sacrificed instances, so the sender's reply could then depend on them. `tests/test_vole.cpp` runs a whole session with a wrong d (the `d_tree` hook) and checks that the receiver aborts after sending only V2 and V4.

**What a malicious party can do.**

- **A malicious sender** can change one of the masked level sums or d. The receiver's leaves are then wrong depending on one bit of a noise position, or on the whole position for d, and the receiver's check fails unless the sender's guess holds: passing needs V_R, which depends on the noise positions of every tree the sender deviated on.
- **A malicious receiver** can send inconsistent COPEe corrections or a wrong COPEe check value. The sender's check then fails unless the receiver guesses the key bits involved, which succeeds for s bits with probability 2^-s, and the sender checks before V5, its first message that depends on Δ_g. A wrong x′ only makes the receiver's own check fail. KOS keeps its OT choices consistent.

`tests/test_vole.cpp` tampers with every message: each run either aborts or ends with correct correlations.

**Costs.** At the headline setting, the corrections c are 8.5 MB; any VOLE with chosen bit inputs over F_p′ needs at least one field element per input. The COPEe base correlations add a fixed (t + 1) × 252 field elements per key (1 MB per key at t = 128), and everything else is under 0.3 MB. With w = 1 the 64 keys make that fixed part 66 MB, which is why w = 16 is the default.

## Deviations and implementation notes

- **Complete formulas in the edge check.** The edge check sums, per class, many points that the sender chose. A malicious sender can make two of them equal conditioned on a guess of the receiver's bits. An incomplete addition formula would then compute a wrong sum exactly when the guess is right, and the abort would leak the guess. The sums therefore use the complete projective formulas (`rcb_madd`, `rcb_dbl`), 8 classes per vector.
- **Exceptional cases elsewhere.** The other 8-lane multiplications use faster Jacobian formulas, which skip the exceptional cases: an accumulator equal to plus or minus the point added. An exceptional case leaves Z = 0, and every later step keeps Z = 0 (`tests/test_simd.cpp` checks this). A nonzero scalar times a point of prime order is never the identity, so the batch routines recompute any such lane with the complete scalar code. The outputs are therefore correct for every input, including scalars and points that an adversary chooses, such as the responses of a Σ-proof. Honest inputs never take the fallback.
- **Fiat–Shamir challenges in the VOLE.** The KOS challenge comes from a hash of the IKNP matrix, and the consistency check's χ from a hash of each group's part of V3, so neither costs a round. Both are secure in the random-oracle model.
- **AES keys.** The GGM trees use the length-doubling PRG x ↦ (π₀(x) ⊕ x, π₁(x) ⊕ x), where π₀ and π₁ are AES under keys derived from the session for each (group, tree, level); leaves become field elements by rejection sampling from AES under a key per tree, so they are exactly uniform below p′; the OT messages are masked with the tweakable correlation-robust hash π(π(x) ⊕ i) ⊕ π(x) of Guo et al. under a key per session. With one fixed key for all trees, as in earlier versions, every node on the receiver's paths would be a target of the same key search: about 2^128 / (t·h·keys) ≈ 2^115 evaluations would find one of them at the headline setting, and with it Δ_g. Keys per level leave one unknown input per key. For the same reason, the base-OT keys (128 bits) are expanded by AES-CTR with a salt per transfer and key in the counter blocks (the IKNP columns and the COPEe values). `tests/test_vole.cpp` checks that the keys and salts of a session are distinct.
- **Security level.** The table tags have 256 bits. With 128-bit tags, a malicious sender could find colliding tags with about 2^64 hash evaluations and use more than M′ boxes, one more per collision, and with about 2^85 it could find three tags alike and exceed the paper's cap of 2M′ (Figure 3); with 256-bit tags, these take about 2^128 and 2^170. The coefficients of the link and tree statements have 144 bits, so that their 3n statements together fail with probability at most 3n·2^-144 per hash. The edge-check coefficients (128 bits), the edge hash and the straight-line proof each fail with probability 2^-128 per hash, the level of AES-128. `python3 tools/bounds.py` evaluates the paper's bounds (Theorems 9.1, 9.2 and 8.1): with the proof in the algebraic group model (Theorem 9.2), every computational term stays below 2^-40 up to about 2^87 operations, and the bound for a corrupted receiver becomes vacuous only near 2^117 operations (w = 16; 2^122.6 with w = 1), against 2^126 for Pollard's rho method on the curve.
- **Base OTs.** They hash public values to the curve by try-and-increment, which is not constant time; the inputs are public.
- **Timing.** On CPUs with AVX-512 IFMA, the operations that either party performs before its last message do not depend on its points. The Y values and the edge check use regular (fixed-window) recoding for every secret scalar in the 8-lane code. The edge check (`edge_check()`, M4) sums the edges of each class; by default (`Params::edge_fixed`, `edge=fixed`) every job of its multi-exponentiation has exactly 16 terms, lanes beyond a class's edges count nothing, and dummy jobs pad the list to ⌊(E + |C|·15)/16⌋, the most that any input can need, so the vector operations are the same for every input. This costs about a third of the edge check (0.36 s at the headline setting) over the earlier schedule (`edge=fast`), whose jobs follow the class sizes; in `paper-results/edge.txt`, the earlier schedule's edge check took 1.026–1.032 s on uniform points and 1.006–1.012 s on clustered points (five sessions each). Times also vary between processes, so `tools/edge_alternate.sh` compares the inputs in ten rounds of four processes, one per schedule and input, in an order that rotates between rounds, each with three sessions on fresh inputs, all on one pinned core. In `paper-results/edge_alternate.txt`, the fixed schedule's edge check took 1.359–1.390 s on clustered points and 1.361–1.390 s on uniform points, and the receiver's M4, which the sender can time, 3.568–3.624 s and 3.573–3.625 s. Clustered points were slower in 1 of the 10 rounds for the edge check and in 5 for M4, the medians differ by 0.3% and 0.01%, and permutation tests on the process medians give p = 0.51 and p = 0.55 (`python3 tools/edge_alternate.py paper-results/edge_alternate.txt`). With the earlier schedule, clustered points were faster in every round, by a median of 2.9% for the edge check and 1.1% for M4 (p < 0.001). The sender's table (`table()`, M5) has M′ entries for every input, but the earlier build (`table=fast`) computed one fixed-base exponentiation per distinct cell and one hash per entry of the covers, and a cover holds 9 to 49 cells at the headline setting, depending on how the point sits on the dyadic grid; so M5's duration told the receiver how the sender's points sit on the grid. By default (`Params::table_fixed`, `table=fixed`) every sender point fills f_max^d slots: its cover is padded in every dimension with dummy cells of random prefixes, every slot costs the same field multiplications (u per cover cell), one fixed-base exponentiation and one hash, the slots are shuffled before they are sorted, and the slots of dummy cells become the random padding. `dist=aligned` and `dist=misaligned` put every sender coordinate where its cover has the fewest or the most cells (0 and 1 mod 32 at δ = 32). With a radius per sender point, every point fills the same f^d slots whatever its radius, so M5's work does not depend on the radii either. In `paper-results/table.txt` (and `headline.txt` for the default build on uniform points), the earlier build's M5 took 0.493 s on uniform points (median of five sessions), 0.182 s aligned and 0.617 s misaligned, and the default build 0.619–0.628 s over the fifteen sessions of all three, 0.13 s more on uniform points. What remains are memory access patterns (which Y values are loaded, how the sender's records sort), a few scalar additions per class, and, after M5, the lookups, whose number depends on the matches. The scalar fallback for CPUs without AVX-512 IFMA keeps the earlier schedule of the edge check.
- **LPN parameters.** t = 128 noise positions per key, code length ≥ 4·n_g and 40 terms per output. `python3 tools/lpn_bound.py` bounds every linear test against this code (Appendix A of the paper, "Choosing the LPN Parameters"): for all but 2^-40 of the code seeds, at least 153 bits for up to 2^24 correlations per key, 196 bits at the headline setting. With 10 terms per output the same bound gives only 40 bits at 2^16 correlations, so the number of terms matters more than t; halving t to 64 leaves 93 bits. `python3 tools/lpn_bound.py --check` runs the two small-scale checks of the appendix (needs numpy). Information-set decoding needs about 4^t = 2^256 trials, and the algebraic attacks of Briaud–Øygarden (EUROCRYPT 2023) target codes of small rate, while ours has rate 3/4.
- **Hashing.** All hashing uses the spec's construction H(label, data) = SHAKE256("MFPSI/v1" ‖ len(label) ‖ label ‖ data). The table's entries are hashed 8 at a time with the 8-way Keccak.
- **Validation.** Every received point is decoded with full validation: canonical x, on the curve, and the identity only where the spec allows it. Every received scalar must be canonical.

## Citation

The paper: Riddhiman Dutta Roy and Arpita Patra, *Ariadne: Fuzzy PSI Secure Against Both Parties*, Cryptology ePrint Archive, Paper 2026/3623, https://eprint.iacr.org/2026/3623.

```bibtex
@misc{cryptoeprint:2026/3623,
      author = {Riddhiman Dutta Roy and Arpita Patra},
      title = {Ariadne: Fuzzy {PSI} Secure Against Both Parties},
      howpublished = {Cryptology {ePrint} Archive, Paper 2026/3623},
      year = {2026},
      url = {https://eprint.iacr.org/2026/3623}
}
```
