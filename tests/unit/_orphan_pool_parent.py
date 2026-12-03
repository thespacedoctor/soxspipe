"""A parent process that runs a spawn pool and the log-queue manager, for the test that kills it (DY-2515).

Run it as ``python -m tests.unit._orphan_pool_parent <pidDirectory>``. It records the pid of the log-queue manager as
``manager.pid`` and each worker records its own pid as ``worker-<pid>.pid``, then every worker sleeps. The test
kills this process and checks that none of the others outlive it.
"""

from __future__ import annotations

import logging
import multiprocessing
import os
import sys
import time
from importlib import import_module
from pathlib import Path
from typing import Any

WORKER_COUNT = 2
# FAR LONGER THAN ANY TEST: A WORKER THAT IS STILL ALIVE WHEN THE TEST ENDS IS KILLED BY THE TEST
SLEEP_SECONDS = 600


def _record_pid(path: Path, pids: list[int]) -> None:
    """Write the pids to ``path`` so a reader sees all of them or none: the file appears only once it is complete."""
    temporaryPath = path.with_suffix(".tmp")
    temporaryPath.write_text("\n".join(str(pid) for pid in pids))
    os.replace(temporaryPath, path)


def manager_probe() -> dict[str, bool]:
    """Run inside the log-queue manager process: say whether that process has imported the `soxspipe` package."""
    return {"hasSoxspipe": "soxspipe" in sys.modules}


def hold(inputDict: dict[str, Any], log: Any, pidDirectory: str, **kwargs: Any) -> dict[str, Any]:
    """Record this worker's pid, then sleep until something kills it."""
    _record_pid(Path(pidDirectory, f"worker-{os.getpid()}.pid"), [os.getpid()])
    time.sleep(SLEEP_SECONDS)
    return {"status": "pass", "sof": inputDict["sof"]}


def main(pidDirectory: str) -> None:
    """Start the log-queue manager and a pool of ``WORKER_COUNT`` workers that all hold."""
    reducerModule = import_module("soxspipe.commonutils.reducer")
    log = logging.getLogger("orphan-pool-parent")
    with reducerModule._worker_log_queue(log):
        managerPids = [child.pid for child in multiprocessing.active_children()]
        _record_pid(Path(pidDirectory, "manager.pid"), managerPids)
        reducerModule._run_in_spawn_pool(
            function=hold,
            inputDicts=[{"sof": f"{index}.sof", "command": "hold"} for index in range(WORKER_COUNT)],
            poolSize=WORKER_COUNT,
            log=log,
            pidDirectory=pidDirectory,
        )


if __name__ == "__main__":
    main(sys.argv[1])
