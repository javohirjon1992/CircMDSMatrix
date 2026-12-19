"""Record separate Linux/WSL child-process peak RSS, including preprocessing."""
import json, os, sys
from pathlib import Path
output = Path(sys.argv[1])
output.mkdir(parents=True, exist_ok=True)
results = {}
for mode in ('linear', 'sorted'):
    log = output / f'memory_{mode}.log'
    with log.open('w') as f:
        pid = os.fork()
        if pid == 0:
            os.dup2(f.fileno(), 1)
            os.dup2(f.fileno(), 2)
            os.execl('build/memory_probe', 'build/memory_probe', mode)
        _, status, usage = os.wait4(pid, 0)
        if not os.WIFEXITED(status) or os.WEXITSTATUS(status) != 0:
            raise RuntimeError(f'memory probe failed: {mode}')
        results[mode] = usage.ru_maxrss
    with log.open('a') as f:
        f.write(f'wait4 peak RSS: {usage.ru_maxrss} KiB\n')
(output / 'memory_probe.json').write_text(json.dumps(results) + '\n')
print(results)
