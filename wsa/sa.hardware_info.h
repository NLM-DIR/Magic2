
/*
 * saGetGpuInfo  [all platforms]
 *
 * Probes for CUDA-capable GPU devices and returns the count.
 * Optionally fills *bestDevice with the index of the device having
 * the most free memory, suitable for passing to cudaSetDevice().
 *
 * This call is safe on machines with no CUDA runtime and on non-Linux
 * platforms: the CUDA entry points are loaded via dlopen() at runtime
 * so the binary has no link-time dependency on libcuda.
 *
 * Return value:
 *    > 0   number of CUDA devices found; *bestDevice set if non-NULL
 *      0   no CUDA-capable device present or driver not loaded
 *     -1   CUDA runtime found but device query failed (driver mismatch,
 *          device in exclusive mode, etc.); treat as 0 for respawn
 *          decisions, but optionally log a warning.
 *
 * Typical cost: 5–50 ms on first call (driver initialisation);
 * result is cached — subsequent calls return immediately.
 *
 * RESPAWN USAGE in sa.hardware_info.c / sa.main.c
 * ------------------------------------------------
 *
 *   int bestDev = -1 ;
 *   int ngpu = saGetGpuInfo (&bestDev) ;
 *
 *   if (ngpu > 0)
 *     {
 *       // build "numactl ... magic2_gpu --numactl --gpu-device=N ..."
 *       // and re-exec; bestDev carries the selected device index
 *     }
 *
 * Pass NULL for bestDevice if you only need presence/absence:
 *
 *   if (saGetGpuInfo (NULL) > 0)
 *       use_gpu_binary () ;
 *
 * CACHING
 * -------
 * The result of the first call is stored in a static local variable.
 * The probe is never repeated in the same process.  This is safe
 * because GPU topology does not change while a process is running,
 * and because saGetGpuInfo() is intended to be called only in the
 * initialisation phase, before any threads are created.
 */
int saGetGpuInfo (int *bestDevice) ;

#ifndef HARWARE_INFO_H
#define HARWARE_INFO_H
/*
 * sa.harware_info.h
 *
 * Public API for sa.utils.c — hardware interrogation for sortalign.
 * Include this header wherever these functions are called.
 *
 * TYPICAL CALL SEQUENCE IN sa.main.c
 * ------------------------------------
 *
 *   ── first invocation ─────────────────────────────────────────────
 *
 *   #ifdef __linux__
 *   if (numactl_is_available && !already_under_numactl)
 *     {
 *       int node = saGetBestNumaNode () ;   // ~200 ms
 *       if (node >= 0)
 *         {
 *           // build "numactl --cpunodebind=N --membind=N ./prog ..." 
 *           // and re-exec via execvp(), which gives access to the exit code
 *         }
 *       // node == -1: no allowed node, fall through
 *     }
 *   #endif
 *
 *   ── second invocation (or first on non-NUMA / non-Linux) ─────────
 *
 *   int   ncpus      = saGetNodeCpus () ;       // immediate
 *   int   maxthreads = saGetMaxThreads () ;      // immediate
 *   long  ramkb      = saGetAvailableRamKb () ;  // immediate
 *
 *   // ... later, before spawning a new thread or large allocation:
 *   if (saGetAvailableRamKb () > MIN_RAM_PER_THREAD_KB)
 *       spawn_thread () ;
 */


/*
 * saGetBestNumaNode  [Linux only]
 *
 * Measures CPU load across the NUMA nodes that this process is allowed to
 * use (~200 ms, immediate if there is only one) and returns the index
 * of the least-loaded allowed node.
 *
 * Return value:
 *    >= 0   pass this to:  numactl --cpunodebind=<N> --membind=<N>
 *           (0 on a single-node machine)
 *    -1     no node with allowed CPUs and allowed memory;
 *           skip the numactl re-exec and continue directly.
 *
 * Call only on Linux, only when numactl is available, and only before
 * any threads have been created.
 */
#ifdef __linux__
int saGetBestNumaNode (void) ;

/*
 * saGetNodeAllowedCpus  [Linux only]
 *
 * If a batch system or taskset only gives us a part of the CPUs of the node,
 * fills buf with their list, to be passed to: numactl --physcpubind=<list>
 * and returns their number.  Returns 0 if we may use the whole node.
 */
int saGetNodeAllowedCpus (int node, char *buf, int size) ;
#endif

/*
 * saGetNodeCpus  [all platforms]
 *
 * Returns the number of logical CPUs available to this process.
 *   - After numactl binding : CPUs of the bound node only.
 *   - Without numactl       : all online CPUs on the machine.
 *   - macOS / other Unix    : total logical CPUs.
 *
 * No sleep.  Always returns >= 1.
 * Use this value as the upper bound when deciding thread count.
 */
int saGetNodeCpus (void) ;

/*
 * saGetMaxThreads  [all platforms]
 *
 * Returns the OS ceiling on virtual thread registrations for this
 * process (the limit before pthread_create would fail).
 *
 * This is NOT the recommended concurrency level — use saGetNodeCpus()
 * and saGetAvailableRamKb() to decide that.
 *
 * Return value:
 *    > 0    soft RLIMIT_NPROC limit (Linux)
 *    -1     unlimited or not determinable; apply your own cap
 *           (256 is a safe default for most RNA-aligner workloads)
 *
 * No sleep.
 */
int saGetMaxThreads (void) ;

/*
 * saGetAvailableRamKb  [all platforms, re-callable]
 *
 * Returns currently available RAM in KB, scoped to the NUMA node the
 * process is bound to when possible.
 *
 * May be called periodically to decide whether to launch a new thread
 * or allocate a large buffer.  Safe every few seconds.
 * Do NOT call in a tight inner loop.
 *
 * The value is an estimate — the kernel may reclaim cached pages at
 * any time.  Treat it as a planning heuristic.
 *
 * Typical cost: 0.02–0.10 ms on Linux; < 0.05 ms on macOS.
 */
long saGetAvailableRamKb (void) ;


#endif  /* HARWARE_INFO_H */
