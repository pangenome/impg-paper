#!/usr/bin/env python3
"""Temporary disk of one run, every INTERVAL s, until process ROOT_PID ends. Usage: monitor.py ROOT_PID TEMP_DIR MOUNT MIN_FREE_GB OUT.tsv
Processes = ROOT_PID and all its descendants (from /proc/*/stat parent ids). For each process, the regular files open in
/proc/PID/fd that are deleted (FastGA unlinks its _pair.PID.N.N seed-pair files right after opening them, so du misses
them), counted once per (device, inode): size = st_size, alloc = st_blocks x 512. Visible = files under TEMP_DIR.
total = deleted + visible. Also the summed VmRSS of the processes and the free bytes of MOUNT (statvfs f_bavail).
Watchdog: when MOUNT has less than MIN_FREE_GB GB free, sends SIGTERM to the process group of ROOT_PID (the run is
started with setsid, so the group holds only the run). Entries that vanish between listing and stat (a process exits,
a file is closed) are counted in the 'vanished' column, never hidden. Prints the peaks at the end."""
import os, signal, sys, time
pid0, tmp, mount, min_free, out = int(sys.argv[1]), os.path.realpath(sys.argv[2]), sys.argv[3], float(sys.argv[4]), sys.argv[5]
INTERVAL = 2.0
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] monitor {pid0}: {m}", file=sys.stderr, flush=True)
def tree():
    kids = {}
    for d in os.listdir('/proc'):
        if not d.isdigit(): continue
        try: s = open(f'/proc/{d}/stat').read()
        except (FileNotFoundError, ProcessLookupError): continue  # exited while listing: not part of the sample
        kids.setdefault(int(s[s.rindex(')') + 2:].split()[1]), []).append(int(d))
    todo, seen = [pid0], []
    while todo:
        p = todo.pop(); seen.append(p); todo += kids.get(p, [])
    return seen
def alive():  # running, not a zombie waiting for its parent
    try: return open(f'/proc/{pid0}/stat').read().rsplit(') ', 1)[1][0] != 'Z'
    except (FileNotFoundError, ProcessLookupError): return False
cols = ['epoch', 'elapsed_s', 'pids', 'deleted_files', 'deleted_outside_tmp', 'deleted_bytes', 'deleted_alloc', 'visible_files',
        'visible_bytes', 'visible_alloc', 'total_bytes', 'total_alloc', 'tree_rss_kib', 'mount_free_bytes', 'vanished']
peak = dict.fromkeys(cols, 0); min_freeb = None; t0 = time.time(); killed = False; n = 0
log(f'temp dir {tmp}, mount {mount}, watchdog at {min_free} GB free, every {INTERVAL} s, writing {out}')
with open(out, 'w') as o:
    print('\t'.join(cols), file=o, flush=True)
    while alive():
        pids, dele, van, rss, outside, paths = tree(), {}, 0, 0, 0, set()
        for p in pids:
            try:
                rss += next((int(l.split()[1]) for l in open(f'/proc/{p}/status') if l.startswith('VmRSS:')), 0)
                for fd in os.listdir(f'/proc/{p}/fd'):
                    try:
                        target = os.readlink(f'/proc/{p}/fd/{fd}')
                        if not target.endswith(' (deleted)') or not target.startswith('/'): continue
                        st = os.stat(f'/proc/{p}/fd/{fd}')
                    except (FileNotFoundError, ProcessLookupError): van += 1; continue
                    if (st.st_mode & 0o170000) != 0o100000: continue
                    if (st.st_dev, st.st_ino) not in dele and not target.startswith(tmp + '/'): outside += 1; paths.add(target)
                    dele[(st.st_dev, st.st_ino)] = (st.st_size, st.st_blocks * 512)
            except (FileNotFoundError, ProcessLookupError): van += 1
        vis = [0, 0, 0]
        for d, _, fs in os.walk(tmp):
            for f in fs:
                try: st = os.lstat(os.path.join(d, f))
                except FileNotFoundError: van += 1; continue
                vis[0] += 1; vis[1] += st.st_size; vis[2] += st.st_blocks * 512
        sv = os.statvfs(mount); free = sv.f_bavail * sv.f_frsize
        db, da = sum(x[0] for x in dele.values()), sum(x[1] for x in dele.values())
        row = dict(zip(cols, [int(time.time()), round(time.time() - t0, 1), len(pids), len(dele), outside, db, da, vis[0], vis[1],
                              vis[2], db + vis[1], da + vis[2], rss, free, van]))
        print('\t'.join(map(str, row.values())), file=o, flush=True)
        for k in cols: peak[k] = max(peak[k], row[k])
        min_freeb = free if min_freeb is None else min(min_freeb, free)
        if paths and n % 30 == 0: log(f'deleted open files outside the temp dir: {sorted(paths)[:5]}')
        if n % 30 == 0: log(f"{row['elapsed_s']} s: {len(pids)} processes, deleted {len(dele)} files {db / 1e9:.2f} GB, visible {vis[1] / 1e9:.2f} GB, rss {rss / 2**20:.2f} GiB, free {free / 1e9:.0f} GB")
        if free < min_free * 1e9 and not killed:
            log(f'watchdog: {free / 1e9:.0f} GB free < {min_free} GB, SIGTERM to process group {os.getpgid(pid0)}')
            os.killpg(os.getpgid(pid0), signal.SIGTERM); killed = True
        n += 1; time.sleep(INTERVAL)
log(f'end after {n} samples; peaks: ' + ', '.join(f'{k} {peak[k]}' for k in cols[2:]) + f'; min mount free {min_freeb}; watchdog fired {killed}')
print(f"PEAK\ttotal_bytes={peak['total_bytes']}\ttotal_alloc={peak['total_alloc']}\tdeleted_bytes={peak['deleted_bytes']}\tvisible_bytes={peak['visible_bytes']}\ttree_rss_kib={peak['tree_rss_kib']}\tmin_free_bytes={min_freeb}\twatchdog={int(killed)}\tsamples={n}")
