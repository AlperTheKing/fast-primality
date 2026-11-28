"""Record the requested process listing and a sampled CPU inventory when ps is unavailable."""
import ctypes as ct
import os
import subprocess
import time

PS_COMMAND = 'ps -axo pid,pcpu,comm | sort -k2 -nr | head -20'


def sampled_processes():
    # rusage_info_v0 stores times in Mach absolute ticks. The start timestamp
    # keeps a recycled PID from being counted as the original process.
    lib = ct.CDLL('/usr/lib/libproc.dylib', use_errno=True)
    scale = (ct.c_uint32 * 2)()
    if lib.mach_timebase_info(ct.byref(scale)) != 0:
        raise OSError('mach_timebase_info failed')

    def snapshot():
        capacity = lib.proc_listallpids(None, 0) + 128
        ids = (ct.c_int * capacity)()
        count = lib.proc_listallpids(ids, ct.sizeof(ids))
        if count <= 0 or count >= capacity:
            raise OSError('incomplete process enumeration')
        result = {}
        for pid in ids[:count]:
            info = (ct.c_uint64 * 12)()
            if lib.proc_pid_rusage(pid, 0, ct.byref(info)) == 0:
                result[pid, info[10]] = (info[2] + info[3], time.monotonic_ns())
        return count, result

    listed_a, a = snapshot()
    time.sleep(1)
    listed_b, b = snapshot()
    rows = []
    for pid, start in a.keys() & b.keys():
        t0, w0 = a[pid, start]
        t1, w1 = b[pid, start]
        pcpu = 100 * (t1 - t0) * scale[0] / scale[1] / (w1 - w0)
        if pcpu > 50:
            name = ct.create_string_buffer(4096)
            lib.proc_pidpath(pid, name, len(name))
            rows.append(dict(pid=pid, pcpu=round(pcpu, 3), command=os.path.basename(os.fsdecode(name.value))))
    return dict(method='One-second difference of libproc process CPU counters',
                listed_at_start=listed_a, listed_at_end=listed_b, readable_at_start=len(a),
                readable_at_end=len(b), matched=len(a.keys() & b.keys()),
                over_50_percent=sorted(rows, key=lambda row: -row['pcpu']))


def preflight():
    process = subprocess.run(['/bin/zsh', '-o', 'pipefail', '-c', PS_COMMAND],
                             capture_output=True, text=True)
    data = dict(command=PS_COMMAND, returncode=process.returncode, stdout=process.stdout,
                stderr=process.stderr)
    if process.returncode:
        data['fallback'] = sampled_processes()
    else:
        listing = subprocess.check_output(['ps', '-axo', 'pid,pcpu,comm'], text=True)
        data['over_50_percent'] = []
        for line in listing.splitlines()[1:]:
            pid, pcpu, name = line.split(None, 2)
            if float(pcpu) > 50:
                data['over_50_percent'].append(dict(pid=int(pid), pcpu=float(pcpu), command=name))
    data['load_average_1_5_15'] = os.getloadavg()
    return data
