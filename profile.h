// profile.h -- lightweight time and memory profiler for yoneda2.
//
// Everything is printed to stderr, prefixed "[PROF]", so it never mixes with the
// product table on stdout.  Environment variables:
//   YONEDA2_PROFILE            0 / "off": nothing recorded or printed
//                              1 (default): coarse steps, progress lines, summary
//                              2: also the fine-grained scopes (one per phi row; slower)
//   YONEDA2_PROFILE_HEARTBEAT  seconds between heartbeat lines (default 300, 0 = off)
//
// What is measured
//   Time:   per named step, number of calls / total seconds / longest call.
//   Memory: two different things, deliberately both reported:
//     rss / peak  -- what the operating system charges the process (VmRSS / VmHWM in
//                    /proc/self/status).  "peak" is the number a batch-system memory limit
//                    is compared against.  It includes allocator overhead and memory freed
//                    by the program but not yet returned to the system.
//     heap / heap_peak -- bytes currently held by live allocations made by the program
//                    (every operator new/delete is counted, in all source files).  This is
//                    the memory actually in use by data structures, so differences of
//                    "heap" across a step tell you how much data that step left behind.
//   If rss is much larger than heap, the difference is fragmentation / not-yet-returned
//   memory, not live data.
//   Per step the summary table gives "net MB" (heap after minus heap before, summed over
//   calls: what the step left allocated), "peak+ MB" (the highest heap reached during the
//   step above its starting heap, max over calls: the step's transient working space) and
//   "allocs" (number of allocations made, summed over calls).
//
// Usage
//   PROF_SCOPE("name");        times and meters the rest of the enclosing block
//   PROF_SCOPE_FINE("name");   same, only recorded at YONEDA2_PROFILE>=2
//   prof_mark("text");         progress line now: time, rss, peak, heap, heap_peak
//   prof_report(n);            summary table of the n costliest steps (0 = all)
//   prof::live_bytes();        current heap in bytes
//
// The allocation counting is compiled in by defining PROF_DEFINE_ALLOC in exactly one
// source file before including this header (yoneda2.cpp does); it then covers the whole
// program.  Scopes may nest (a parent's numbers include its children's).  Net/peak figures
// are only meaningful for scopes not run concurrently from several threads.
#ifndef PROFILE_H
#define PROFILE_H

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <map>
#include <mutex>
#include <string>
#include <thread>
#include <sched.h>
#include <time.h>
#include <vector>

namespace prof {

inline int level() {
    static int lv = [] {
        const char *e = getenv("YONEDA2_PROFILE");
        if (!e || !*e) return 1;
        if (!strcmp(e, "off")) return 0;
        return atoi(e);
    }();
    return lv;
}

// CPU seconds used by the whole process (all threads) so far.
inline double cpu_now() {
    timespec ts; clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}
// Number of cores this process may run on (respects the Slurm cpuset).
inline int ncpus() {
    static int n = [] {
        cpu_set_t cs; CPU_ZERO(&cs);
        if (sched_getaffinity(0, sizeof cs, &cs) == 0) { int c = CPU_COUNT(&cs); if (c > 0) return c; }
        return 1;
    }();
    return n;
}

inline double now() {
    using clk = std::chrono::steady_clock;
    static const clk::time_point t0 = clk::now();
    return std::chrono::duration<double>(clk::now() - t0).count();
}

// ---- operating-system view of memory --------------------------------------------------
inline double proc_status_gb(const char *key) {
    FILE *f = fopen("/proc/self/status", "r");
    if (!f) return -1;
    char line[256];
    double gb = -1;
    size_t klen = strlen(key);
    while (fgets(line, sizeof line, f))
        if (!strncmp(line, key, klen)) {
            gb = atof(line + klen) / (1024.0 * 1024.0);
            break;
        }
    fclose(f);
    return gb;
}
inline double rss_gb()  { return proc_status_gb("VmRSS:"); }
inline double peak_gb() { return proc_status_gb("VmHWM:"); }

// ---- program's own view: live heap bytes (maintained by the replaced operator new) ----
struct Counters {
    std::atomic<long> live{0};         // bytes in live allocations
    std::atomic<long> window_peak{0};  // highest live since the innermost active scope began
    std::atomic<long> hw{0};           // highest live since program start
    std::atomic<long> allocs{0};       // number of allocations so far
};
inline Counters &ctr() { static Counters c; return c; }

// Each thread keeps a private tally of its net allocation and allocation count, and publishes
// it to the shared atomics only once it exceeds PROF_FLUSH_BYTES (or every 4096 operations),
// so that heavily multithreaded allocation does not fight over shared cache lines.  The shared
// numbers therefore lag by at most a few hundred KB per thread; flush_local() makes the
// calling thread's tally exact (called at scope boundaries and progress lines).
static const long PROF_FLUSH_BYTES = 256 * 1024;
struct LocalTally { long delta = 0; long n = 0; };
inline LocalTally &local_tally() { static thread_local LocalTally t; return t; }
inline void flush_local() {
    LocalTally &t = local_tally();
    if (t.delta == 0 && t.n == 0) return;
    Counters &c = ctr();
    long l = c.live.fetch_add(t.delta, std::memory_order_relaxed) + t.delta;
    if (t.n) c.allocs.fetch_add(t.n, std::memory_order_relaxed);
    t.delta = 0; t.n = 0;
    long w = c.window_peak.load(std::memory_order_relaxed);
    while (l > w && !c.window_peak.compare_exchange_weak(w, l, std::memory_order_relaxed)) {}
    long h = c.hw.load(std::memory_order_relaxed);
    while (l > h && !c.hw.compare_exchange_weak(h, l, std::memory_order_relaxed)) {}
}
inline void note_alloc(long n) {
    LocalTally &t = local_tally();
    t.delta += n; ++t.n;
    if (t.delta > PROF_FLUSH_BYTES || t.n >= 4096) flush_local();
}
inline void note_free(long n) {
    LocalTally &t = local_tally();
    t.delta -= n;
    if (t.delta < -PROF_FLUSH_BYTES) flush_local();
}

inline long live_bytes() { return ctr().live.load(std::memory_order_relaxed); }
inline long heap_peak_bytes() { return ctr().hw.load(std::memory_order_relaxed); }
inline double gb(long bytes) { return bytes / 1073741824.0; }
inline double mb(long bytes) { return bytes / 1048576.0; }

// ---- per-step statistics ----------------------------------------------------------------
struct Stat {
    long calls = 0;
    double total = 0, longest = 0;
    long net = 0;     // sum over calls of (heap after - heap before)
    long peak = 0;    // max over calls of (heap peak during - heap before)
    long allocs = 0;  // sum over calls of allocations made
    double cpu = 0;   // sum over calls of process CPU seconds used during the step
};

struct Registry {
    std::mutex mu;
    std::map<std::string, Stat> stats;
    std::vector<const char *> active;                       // names of the running steps
    std::vector<std::pair<std::string, long>> checkpoints;  // (label, heap) at each prof_mark
};
// Deliberately leaked so it is still alive when the atexit summary runs.
inline Registry &registry() { static Registry *r = new Registry; return *r; }

inline void report(int top_n = 0, bool checkpoints = false);

// ---- CPU-utilisation sampler: every YONEDA2_UTIL_INTERVAL seconds (default 2) records
// utilisation = (process CPU seconds) / (wall seconds * cores available) over that interval.
struct UtilStats {
    std::mutex mu;
    double wall = 0, cpu = 0, wall_gt50 = 0, wall_gt25 = 0, wall_le125 = 0;
};
inline UtilStats &util() { static UtilStats *u = new UtilStats; return *u; }
inline void util_loop(double every) {
    double w0 = now(), c0 = cpu_now();
    const bool verbose = getenv("YONEDA2_UTIL_VERBOSE") != nullptr;
    for (;;) {
        std::this_thread::sleep_for(std::chrono::milliseconds((long)(every * 1000)));
        double w1 = now(), c1 = cpu_now();
        double dw = w1 - w0, dc = c1 - c0;
        w0 = w1; c0 = c1;
        if (dw <= 0) continue;
        double u = dc / dw / ncpus();
        UtilStats &s = util();
        std::lock_guard<std::mutex> g(s.mu);
        s.wall += dw; s.cpu += dc;
        if (u > 0.5) s.wall_gt50 += dw;
        if (u > 0.25) s.wall_gt25 += dw;
        if (u <= 0.125) s.wall_le125 += dw;
        if (verbose) fprintf(stderr, "[UTIL] t=%9.1fs util=%5.1f%%\n", w1, 100 * u);
    }
}

// Periodic heartbeat: while a long step runs, prints what is running and how much memory
// is in use, so that even a job killed by the memory limit leaves a trail.
inline void heartbeat_loop(double every) {
    for (;;) {
        std::this_thread::sleep_for(std::chrono::milliseconds((long)(every * 1000)));
        std::string stack;
        {
            Registry &r = registry();
            std::lock_guard<std::mutex> g(r.mu);
            for (auto *n : r.active) stack += (stack.empty() ? "" : " > ") + std::string(n);
        }
        fprintf(stderr, "[PROF] heartbeat t=%9.1fs  rss=%6.2f GB  peak=%6.2f GB  "
                "heap=%6.2f GB  heap_peak=%6.2f GB  in: %s\n",
                now(), rss_gb(), peak_gb(), gb(live_bytes()), gb(heap_peak_bytes()),
                stack.empty() ? "(between steps)" : stack.c_str());
        fflush(stderr);
    }
}

// Starts the heartbeat thread and arranges the exit summary (once).
inline void start_once() {
    static bool done = [] {
        if (level() > 0) {
            atexit([] { report(0, true); });
            const char *e = getenv("YONEDA2_PROFILE_HEARTBEAT");
            double every = (e && *e) ? atof(e) : 300.0;
            if (every > 0) std::thread(heartbeat_loop, every).detach();
            const char *ue = getenv("YONEDA2_UTIL_INTERVAL");
            double uevery = (ue && *ue) ? atof(ue) : 2.0;
            if (uevery > 0) std::thread(util_loop, uevery).detach();
        }
        return true;
    }();
    (void)done;
}

inline void report(int top_n, bool checkpoints) {
    if (level() == 0) return;
    Registry &r = registry();
    std::lock_guard<std::mutex> g(r.mu);
    std::vector<std::pair<std::string, Stat>> v(r.stats.begin(), r.stats.end());
    std::sort(v.begin(), v.end(),
              [](const std::pair<std::string, Stat> &a, const std::pair<std::string, Stat> &b) {
                  return a.second.total > b.second.total; });
    fprintf(stderr, "[PROF] ---- summary: elapsed %.1fs  rss %.2f GB  peak %.2f GB  "
            "heap %.2f GB  heap_peak %.2f GB ----\n",
            now(), rss_gb(), peak_gb(), gb(live_bytes()), gb(heap_peak_bytes()));
    {
        UtilStats &u = util();
        std::lock_guard<std::mutex> ug(u.mu);
        if (u.wall > 0)
            fprintf(stderr, "[UTIL] cores=%d  sampled wall=%.0fs  mean utilisation=%.1f%%  "
                    "wall with util>50%%: %.1f%%  util>25%%: %.1f%%  util<=12.5%% (about serial): %.1f%%\n",
                    ncpus(), u.wall, 100 * u.cpu / u.wall / ncpus(),
                    100 * u.wall_gt50 / u.wall, 100 * u.wall_gt25 / u.wall, 100 * u.wall_le125 / u.wall);
    }
    fprintf(stderr, "[PROF] %-44s %8s %11s %11s %10s %10s %12s %9s %7s\n",
            "step", "calls", "total(s)", "longest(s)", "net MB", "peak+ MB", "allocs", "cpu(s)", "util%");
    int shown = 0;
    for (auto &p : v) {
        if (top_n > 0 && shown++ >= top_n) break;
        fprintf(stderr, "[PROF] %-44s %8ld %11.2f %11.2f %10.1f %10.1f %12ld %9.1f %7.1f\n",
                p.first.c_str(), p.second.calls, p.second.total, p.second.longest,
                mb(p.second.net), mb(p.second.peak), p.second.allocs, p.second.cpu,
                p.second.total > 0 ? 100 * p.second.cpu / p.second.total / ncpus() : 0.0);
    }
    if (checkpoints) {
        fprintf(stderr, "[PROF] ---- heap at each progress line (growth since the previous one) ----\n");
        long prev = 0;
        for (auto &c : r.checkpoints) {
            fprintf(stderr, "[PROF] heap %9.1f MB  (%+9.1f MB)  %s\n",
                    mb(c.second), mb(c.second - prev), c.first.c_str());
            prev = c.second;
        }
    }
    fflush(stderr);
}

// Times and meters a block.  min_level is the YONEDA2_PROFILE level needed to record it.
struct Scope {
    const char *name;
    double t0, cpu0;
    long heap0, outer_window, allocs0;
    bool on;
    Scope(const char *n, int min_level) : name(n), t0(0), cpu0(0), heap0(0), outer_window(0),
                                          allocs0(0), on(level() >= min_level) {
        if (!on) return;
        start_once();
        {
            Registry &r = registry();
            std::lock_guard<std::mutex> g(r.mu);
            r.active.push_back(name);
        }
        flush_local();
        Counters &c = ctr();
        heap0 = c.live.load(std::memory_order_relaxed);
        allocs0 = c.allocs.load(std::memory_order_relaxed);
        outer_window = c.window_peak.exchange(heap0, std::memory_order_relaxed);
        t0 = now();
        cpu0 = cpu_now();
    }
    ~Scope() {
        if (!on) return;
        double dt = now() - t0;
        double dcpu = cpu_now() - cpu0;
        flush_local();
        Counters &c = ctr();
        long heap1 = c.live.load(std::memory_order_relaxed);
        long mine = c.window_peak.load(std::memory_order_relaxed);
        c.window_peak.store(std::max(outer_window, mine), std::memory_order_relaxed);
        long a = c.allocs.load(std::memory_order_relaxed) - allocs0;
        Registry &r = registry();
        std::lock_guard<std::mutex> g(r.mu);
        if (!r.active.empty()) r.active.pop_back();
        Stat &s = r.stats[name];
        ++s.calls;
        s.total += dt;
        s.cpu += dcpu;
        s.longest = std::max(s.longest, dt);
        s.net += heap1 - heap0;
        s.peak = std::max(s.peak, mine - heap0);
        s.allocs += a;
    }
    Scope(const Scope &) = delete;
    Scope &operator=(const Scope &) = delete;
};

} // namespace prof

#define PROF_CAT2(a, b) a##b
#define PROF_CAT(a, b) PROF_CAT2(a, b)
#define PROF_SCOPE(name)      prof::Scope PROF_CAT(prof_scope_, __LINE__)((name), 1)
#define PROF_SCOPE_FINE(name) prof::Scope PROF_CAT(prof_scope_, __LINE__)((name), 2)

// Progress line: time since start, memory as seen by the OS, and the program's own heap.
inline void prof_mark(const std::string &text) {
    if (prof::level() == 0) return;
    prof::start_once();
    prof::flush_local();
    long heap = prof::live_bytes();
    fprintf(stderr, "[PROF] t=%9.1fs  rss=%6.2f GB  peak=%6.2f GB  heap=%6.2f GB  "
            "heap_peak=%6.2f GB  %s\n",
            prof::now(), prof::rss_gb(), prof::peak_gb(), prof::gb(heap),
            prof::gb(prof::heap_peak_bytes()), text.c_str());
    fflush(stderr);
    prof::Registry &r = prof::registry();
    std::lock_guard<std::mutex> g(r.mu);
    r.checkpoints.emplace_back(text, heap);
}
inline void prof_report(int top_n = 0) { prof::report(top_n, false); }

// ---- allocation counting: replaces global operator new/delete (define in ONE file) -----
#ifdef PROF_DEFINE_ALLOC
#include <malloc.h>
#include <new>
static inline void *prof_alloc(std::size_t n) {
    void *p = std::malloc(n ? n : 1);
    if (!p) throw std::bad_alloc();
    if (prof::level() > 0) prof::note_alloc((long)malloc_usable_size(p));
    return p;
}
static inline void prof_free(void *p) noexcept {
    if (!p) return;
    if (prof::level() > 0) prof::note_free((long)malloc_usable_size(p));
    std::free(p);
}
void *operator new(std::size_t n) { return prof_alloc(n); }
void *operator new[](std::size_t n) { return prof_alloc(n); }
void operator delete(void *p) noexcept { prof_free(p); }
void operator delete[](void *p) noexcept { prof_free(p); }
void operator delete(void *p, std::size_t) noexcept { prof_free(p); }
void operator delete[](void *p, std::size_t) noexcept { prof_free(p); }
#endif

#endif
