#!/usr/bin/env python3
"""Capture reproduction context without device names, usernames or private paths."""
import json, os, platform, subprocess, sys
from datetime import datetime, timezone
from pathlib import Path
import numpy, matplotlib, psutil
out=Path(sys.argv[1])
cpu=platform.processor()
if not cpu and Path('/proc/cpuinfo').exists():
    for line in Path('/proc/cpuinfo').read_text().splitlines():
        if line.startswith('model name'):
            cpu=line.partition(':')[2].strip();break
compiler=sys.argv[2] if len(sys.argv)>2 else 'g++'
compiler_version=subprocess.check_output([compiler,'--version'],text=True).splitlines()[0]
info={
    'utc_timestamp':datetime.now(timezone.utc).isoformat(),
    'os':platform.system(),'os_release':platform.release(),'architecture':platform.machine(),
    'processor_reported':cpu, 'logical_cpus':os.cpu_count(),
    'physical_cpus_reported':psutil.cpu_count(logical=False),
    'memory_bytes_reported':psutil.virtual_memory().total,
    'python':platform.python_version(),'numpy':numpy.__version__,
    'matplotlib':matplotlib.__version__,'psutil':psutil.__version__,
    'compiler':compiler_version,'compiler_flags':['-O3','-std=c++17'],
    'note':'Reported environment; no physical device or hardware synthesis claim.'
}
(out/'reproduction_environment.json').write_text(json.dumps(info,indent=2)+'\n')
