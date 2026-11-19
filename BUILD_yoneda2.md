# Building yoneda2

Minimal build steps to get `yoneda2` (and its prerequisite data-generating tools) running.
For the full project's build options see `README.md`.

```
cmake -B build -S .
cmake --build build --target yoneda2 mr_ex mr_mot motTab e2p -j4
/bin/cp -f build/yoneda2 build/mr_ex build/mr_mot build/motTab build/e2p .
```

- `mr_ex`, `mr_mot`, `motTab`, `e2p` generate the resolution/multiplication-table data files
  that `yoneda2` reads; build them alongside it.
- The last `cp` step is required: `cmake --build` only updates binaries under `build/`, not
  the repo-root copies actually invoked (e.g. `./yoneda2`) — re-run it after every rebuild.
- If configure fails with a missing-source error for the `yoneda` target, that target was
  removed (see git log on CMakeLists.txt) because `yoneda.cpp`, the deprecated prior
  implementation, is intentionally absent from this checkout and out of scope.

Minimal example for running:

./build/e2p 40  
./build/motTab 40
./build/mr_ex 40 32
./build/mr_mot 40 30
./yoneda2 40 30 4 6 6 9

which computes {4-6} * {6-9}. E.g. you can check this equals ./yoneda2 40 30 6 9 4 6

There is also a "table mode"
./yoneda2 40 30 4 6
which computes {4-6} times all generators in range.

## Running large cases

yoneda2 uses OpenMP, so set `OMP_NUM_THREADS` to the number of cores you have. With several
threads, glibc's malloc becomes a bottleneck (threads contend over billions of small
allocations); preloading jemalloc removes most of that. For example, with degree-100 data:

    OMP_NUM_THREADS=8 OMP_WAIT_POLICY=passive LD_PRELOAD=/usr/lib64/libjemalloc.so.1 \
        ./yoneda2 100 49 1 2 > products.txt 2> log.txt

(adjust the jemalloc path for your system). The product table goes to stdout; progress and
a profile summary (time, memory, CPU utilisation per step) go to stderr.

- Products are only printed when they land within the resolution's range,
  deg(alpha) + deg(beta) <= max_deg.
- Memory: at degree 100 / length 49, multiplication by h5 peaked at about 28 GB, and
  products by all indecomposables through filtration 7 fit in 80 GB.
- Each finished level k of the chain map is cached as `<md>_yoneda2_<bs>_<bb>_phi<k>`
  (about 5 GB in total for h2 at degree 100) and reused by later runs with the same beta.
  Delete these files whenever the resolution is regenerated.
- Debug switches: `YONEDA2_SERIAL_ECHELON=1` (old serial row reduction),
  `YONEDA2_SYNC_SAVE=1` (save levels in the foreground), `YONEDA2_KEEP_ALL_PHI=1`
  (keep every level of the chain map in memory).
